#!/usr/bin/env python3
"""Create CONQUEST run directories for finite-difference Born effective charges.

Each atom (or a chosen subset) is displaced by +delta and -delta along the
Cartesian x, y and z axes, one coordinate at a time, from a reference
calculation directory.  The cell may be general (non-orthogonal): with
fractional coordinates, the Cartesian step is converted with the inverse
lattice, so it may change several fractional coordinates.
Every run directory receives a copy of the reference Conquest_input (with
``Process.Job pol`` and ``Process.BerryDirection 0`` set so that
PostProcessCQ writes the Berry-phase data for all three directions), the
displaced coordinates and the files listed with --copy (the *.ion files of
REF by default), at the same relative paths.  With General.PAOFromFiles T
the ion files named in ChemicalSpeciesLabel are copied as well (relative
paths inside REF; absolute paths are used as they are).  The coordinates
are written to the base name of
IO.Coordinates inside each run directory; IO.Coordinates is set to that
name and any Process.Coordinates is removed, so that CONQUEST and
PostProcessCQ both read the displaced structure.  A Conquest_input for the
final ``Process.Job bec`` step is written to the output directory, with
the Process.PolarisationRuns block listing the reference first.  Keywords
are replaced with CONQUEST's label matching (case and the characters
``.``, ``_``, ``-`` ignored; ``Keyword = value`` and ``Keyword=value`` are
the same as ``Keyword value``): every earlier occurrence is removed.

Workflow (a bash script; it stops at the first failure, so that the last step
never uses an incomplete or older set of runs):
    set -e
    python3 make_bec_displacements.py REF OUT --delta 0.02
    for d in OUT/ref OUT/a*; do
        (cd "$d"; mpirun Conquest; PostProcessCQ)
    done
    cd OUT
    PostProcessCQ          # Process.Job bec

After a failure, delete Process.BerryFile (default BerryPolarisation.dat) in
the directory concerned if it is there, repeat the two commands in it and in
those after it, then run the last step.

The reference Conquest_input must already be set up for the Berry phase:
static diagonalisation, Diag.MPMesh, and IO.outputWF with IO.maxnoWF and a
WaveFunctionsOut block covering all occupied bands.

Only the Python standard library is used.
"""
import argparse
import math
import os
import re
import shlex
import shutil
import sys

BOHR_TO_ANG = 0.52917721067  # as CONQUEST units.module.f90


# Characters of CONQUEST's tokens besides letters and digits (fdf_parse in
# input_module.f90); '<' is a token by itself, everything else separates
TOKEN_CHARS = set("$%&*+-./@^_~")


def fdf_tokens(line):
    """Tokens of an input line as (start, end) slices, split as CONQUEST's
    fdf_parse does: '=', ':', ',' and other characters outside TOKEN_CHARS
    separate tokens like blanks, '!', '#' and ';' start a comment, and a
    quoted string is one token without its delimiters (to the end of the line if
    it is not closed)."""
    toks, in_token, quote = [], False, None
    for i, c in enumerate(line.rstrip()):
        if quote:
            if c == quote:
                quote, in_token = None, False
            else:
                toks[-1][1] = i + 1
        elif c in "!#;":
            break
        elif (c.isascii() and c.isalnum()) or c in TOKEN_CHARS or (c in "\"'`" and in_token):
            if not in_token:
                in_token = True
                toks.append([i, i])
            toks[-1][1] = i + 1
        elif c == "<":
            toks.append([i, i + 1])
            in_token = False
        elif c in "\"'`":
            quote, in_token = c, True
            toks.append([i + 1, i + 1])
        else:
            in_token = False
    return [(a, b) for a, b in toks]


def token_strings(line):
    return [line[a:b] for a, b in fdf_tokens(line)]


def directive(line):
    """('block', name) or ('endblock', name) if the line opens or closes a
    block, else (None, ''); compared as tokens, as CONQUEST does."""
    toks = token_strings(line) + ["", ""]
    first = toks[0].lower()
    if first in ("%block", "%endblock"):
        return first[1:], norm_label(toks[1])
    return None, ""


def norm_label(label):
    """CONQUEST label matching: case and the characters . _ - are ignored."""
    return re.sub(r"[._-]", "", label).lower()


def read_keywords(path):
    """Keyword -> (first value token, whole value as fdf_string returns it) of the
    first occurrence (CONQUEST label matching); block contents skipped.  A
    keyword alone on its line is true, as for fdf_boolean."""
    keys = {}
    in_block = False
    with open(path) as fh:
        for raw in fh:
            kind, _ = directive(raw)
            if kind:
                in_block = kind == "block"
                continue
            toks = fdf_tokens(raw)
            if in_block or not toks:
                continue
            value = ("T", "T")
            if len(toks) > 1:
                value = (raw[toks[1][0]:toks[1][1]], raw[toks[1][0]:toks[-1][1]])
            keys.setdefault(norm_label(raw[toks[0][0]:toks[0][1]]), value)
    return keys


def first_token(keys, name, default=None):
    """First value token of a keyword (logicals, integers, units)."""
    return keys.get(norm_label(name), (default, default))[0]


def string_value(keys, name, default=None):
    """Value of a keyword as CONQUEST's fdf_string returns it (file names):
    everything after the label, without the delimiters of a quoted string,
    so a file name may contain spaces, quoted or not."""
    return keys.get(norm_label(name), (default, default))[1]


def read_block(path, name):
    """Lines of the first block ``name`` (CONQUEST label matching); blank lines
    and lines starting with '#' are dropped, as by CONQUEST's input loader."""
    lines, inside = [], False
    with open(path) as fh:
        for raw in fh:
            kind, label = directive(raw)
            if kind == "block":
                inside = label == norm_label(name)
            elif kind == "endblock":
                if inside:
                    return lines
            elif inside and raw.strip() and not raw.lstrip().startswith("#"):
                lines.append(raw.strip())
    return lines if inside else []


def list_fields(line, n):
    """First n fields of a block line, as CONQUEST's list-directed read splits
    them: blanks separate, quoted strings are kept whole."""
    lex = shlex.shlex(line, posix=True)
    lex.whitespace_split = True
    lex.commenters = lex.escape = ""
    return [tok for _, tok in zip(range(n), lex)]


def relative_inside(path, what):
    """A relative path that stays inside the reference directory, normalised."""
    if os.path.isabs(path):
        sys.exit(f"{what} {path}: an absolute path cannot be copied into the run directories")
    norm = os.path.normpath(path)
    if norm in (".", "..") or norm.startswith(".." + os.sep):
        sys.exit(f"{what} {path} lies outside the reference directory; copy it into REF "
                 "or give an absolute path in Conquest_input")
    return norm


def fdf_quote(value):
    """Value written so that fdf_string reads it back unchanged (in quotes if it
    holds a character that separates CONQUEST's tokens)."""
    if any(c in value for c in "'\"`!#;<"):
        sys.exit(f"File name {value!r} contains a quote or one of ! # ; < (not usable in Conquest_input)")
    plain = all((c.isascii() and c.isalnum()) or c in TOKEN_CHARS for c in value)
    return value if plain else f'"{value}"'


def is_true(tok):
    return tok is not None and tok.lower() in ("t", "true", ".true.", "y", "yes")


def read_coords(path):
    """Lattice vectors (rows a_1, a_2, a_3) and atoms of a CONQUEST coordinate file; exits on any
    malformed, truncated or non-finite entry."""
    with open(path) as fh:
        # Fortran list-directed input: commas separate values like blanks
        lines = [l.replace(",", " ") for l in fh if l.strip()]

    def numbers(line, n, what):
        try:
            # Fortran exponent letters D/d (1.0D+01) as E
            vals = [float(re.sub(r"[dD]", "e", v)) for v in line.split()[:n]]
        except ValueError:
            sys.exit(f"{path}: cannot read {what}: {line.strip()!r}")
        if len(vals) < n or not all(math.isfinite(v) for v in vals):
            sys.exit(f"{path}: need {n} finite numbers for {what}: {line.strip()!r}")
        return vals

    if len(lines) < 4:
        sys.exit(f"{path}: truncated coordinate file (no atom count)")
    cell = [numbers(lines[i], 3, f"cell vector {i + 1}") for i in range(3)]
    try:
        nat = int(lines[3].split()[0])
    except (ValueError, IndexError):
        sys.exit(f"{path}: cannot read the number of atoms: {lines[3].strip()!r}")
    if nat < 1:
        sys.exit(f"{path}: number of atoms must be positive")
    if len(lines) < 4 + nat:
        sys.exit(f"{path}: {nat} atoms declared but only {len(lines) - 4} atom lines found")
    atoms = []
    for k, l in enumerate(lines[4:4 + nat]):
        p = l.split()
        if len(p) < 4:
            sys.exit(f"{path}: atom {k + 1} needs x y z species: {l.strip()!r}")
        atoms.append(numbers(l, 3, f"atom {k + 1}") + p[3:])
    return cell, atoms


def is_diagonal(cell):
    return all(cell[i][j] == 0.0 for i in range(3) for j in range(3) if i != j)


def inverse3(m):
    """Inverse of a 3x3 matrix (list of rows)."""
    det = (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
           - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
           + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))
    if abs(det) < 1e-12:
        sys.exit("Singular lattice in the coordinate file")
    return [[(m[(j + 1) % 3][(i + 1) % 3] * m[(j + 2) % 3][(i + 2) % 3]
              - m[(j + 1) % 3][(i + 2) % 3] * m[(j + 2) % 3][(i + 1) % 3]) / det
             for j in range(3)] for i in range(3)]


def write_coords(path, cell, atoms):
    with open(path, "w") as fh:
        for row in cell:
            fh.write(" ".join(f"{v:.12f}" for v in row) + "\n")
        fh.write(f"{len(atoms)}\n")
        for a in atoms:
            fh.write(f"{a[0]:.12f} {a[1]:.12f} {a[2]:.12f} " + " ".join(a[3:]) + "\n")


def set_keys(text, keys, blocks=()):
    """Return Conquest_input text with every occurrence of the keywords in
    ``keys`` (name -> value, or None to delete) and of the blocks in
    ``blocks`` (name -> list of lines, or None to delete) removed, and the
    new values appended once at the end (CONQUEST uses the first occurrence)."""
    want = {norm_label(k): (k, v) for k, v in keys.items()}
    want_blocks = {norm_label(k): (k, v) for k, v in dict(blocks).items()}
    out = []
    skipping = False
    in_block = False
    for raw in text.splitlines():
        kind, label = directive(raw)
        if kind == "block":
            in_block = True
            skipping = label in want_blocks
            if skipping:
                continue
        elif kind == "endblock":
            in_block = False
            if skipping:
                skipping = False
                continue
        elif skipping:
            continue
        elif not in_block and norm_label((token_strings(raw) + [""])[0]) in want:
            continue
        out.append(raw)
    new = [f"{k} {v}" for k, v in want.values() if v is not None]
    for k, v in want_blocks.values():
        if v is not None:
            new += [f"%block {k}"] + list(v) + [f"%endblock {k}"]
    text = "\n".join(out).rstrip("\n") + "\n"
    if new:
        text += "\n# Set by make_bec_displacements.py\n" + "\n".join(new) + "\n"
    return text


def set_process_job(text, job, extra=""):
    """Return Conquest_input text with Process.Job set to ``job`` (all earlier
    occurrences under any CONQUEST spelling removed)."""
    return set_keys(text, {"Process.Job": job}) + extra


def parse_atoms(spec, nat):
    """'1,2,5-8' -> sorted list of 1-based atom indices; exits on errors."""
    sel = set()
    for part in spec.split(","):
        part = part.strip()
        try:
            if "-" in part:
                lo, hi = (int(v) for v in part.split("-"))
                if lo > hi:
                    sys.exit(f"Reversed atom range '{part}'")
                sel.update(range(lo, hi + 1))
            else:
                sel.add(int(part))
        except ValueError:
            sys.exit(f"Cannot read atom selection '{part}' (use e.g. '1,2,5-8')")
    if not sel:
        sys.exit("Empty atom selection")
    if any(i < 1 or i > nat for i in sel):
        sys.exit(f"Atom index out of range 1-{nat}")
    return sorted(sel)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ref", help="reference calculation directory (Conquest_input, coordinates, ions)")
    ap.add_argument("out", help="output directory to create")
    ap.add_argument("--delta", type=float, default=0.02, help="displacement in bohr (default 0.02)")
    ap.add_argument("--atoms", type=str, default="",
                    help="atoms to displace, 1-based, e.g. '1,2,5-8' (default all)")
    ap.add_argument("--one-sided", action="store_true", help="only +delta (forward differences)")
    ap.add_argument("--copy", nargs="*", default=None,
                    help="files to copy from REF into every directory (default: the *.ion files of REF)")
    args = ap.parse_args()

    if not (math.isfinite(args.delta) and args.delta > 0):
        sys.exit("--delta must be a positive number (bohr)")
    inp = os.path.join(args.ref, "Conquest_input")
    keys = read_keywords(inp)
    coord_path = string_value(keys, "IO.Coordinates")
    if coord_path is None:
        sys.exit("IO.Coordinates not found in " + inp)
    proc_coords = string_value(keys, "Process.Coordinates")
    if proc_coords is not None and proc_coords != coord_path:
        print(f"Note: Process.Coordinates {proc_coords} in REF is removed; PostProcessCQ "
              "will read the displaced IO.Coordinates file")
    if is_true(first_token(keys, "IO.PdbIn", "F")):
        sys.exit("PDB coordinate input (IO.PdbIn T) is not supported; use a CONQUEST coordinate file")
    frac = is_true(first_token(keys, "IO.FractionalAtomicCoords", "T"))
    units = (first_token(keys, "General.DistanceUnits", "bohr") or "bohr").lower()
    to_file = 1.0  # bohr -> file distance units
    if units.startswith("a") and not units.startswith("a0"):
        to_file = BOHR_TO_ANG  # file distances in Angstrom
    cell, atoms = read_coords(os.path.join(args.ref, coord_path))
    # Fractional change for a Cartesian step along axis b: rows a_j of the
    # cell give r = sum_j f_j a_j, so df_j = step * (cell^-1)[b][j]
    if is_diagonal(cell):
        if any(not (cell[i][i] > 0) for i in range(3)):
            sys.exit("Cell lengths must be positive")
        frac_step = [[(1.0 / cell[b][b] if j == b else 0.0) for j in range(3)] for b in range(3)]
    else:
        frac_step = inverse3(cell)
    # Every run writes its own data file, read back by the bec step from each
    # run directory: the name must not lead out of the directory
    berry_file = string_value(keys, "Process.BerryFile")
    if berry_file is not None and (berry_file in ("", ".", "..") or "/" in berry_file
                                   or os.sep in berry_file):
        sys.exit(f"Process.BerryFile {berry_file!r}: give a plain file name (no directory); "
                 "each run directory needs its own data file")
    berry_dir = first_token(keys, "Process.BerryDirection", "0")
    if berry_dir != "0":
        print(f"Note: Process.BerryDirection {berry_dir} in REF is replaced by 0 "
              "(BEC needs all three directions)")

    selection = parse_atoms(args.atoms, len(atoms)) if args.atoms else list(range(1, len(atoms) + 1))

    # Files written by this script, in every directory
    coord_name = os.path.basename(coord_path)
    generated = {coord_name, "Conquest_input"}
    if coord_name in ("", "Conquest_input"):
        sys.exit(f"Unusable coordinate file name '{coord_path}'")
    if berry_file is not None:
        generated.add(berry_file)
    copies = args.copy
    if copies is None:
        copies = sorted(f for f in os.listdir(args.ref) if f.endswith(".ion"))
    copies = [relative_inside(f, "--copy") for f in copies]
    # Ion files named in ChemicalSpeciesLabel (General.PAOFromFiles T)
    if is_true(first_token(keys, "General.PAOFromFiles", "F")):
        for line in read_block(inp, "ChemicalSpeciesLabel"):
            try:
                toks = list_fields(line, 4)
            except ValueError:
                sys.exit(f"Cannot read ChemicalSpeciesLabel line {line!r}")
            if len(toks) < 4:
                sys.exit(f"General.PAOFromFiles T but no ion file in ChemicalSpeciesLabel line {line!r}")
            if not os.path.isabs(toks[3]):
                f = relative_inside(toks[3], "Ion file")
                if f not in copies:
                    copies.append(f)
    seen = set()
    for f in copies:
        if f in generated:
            sys.exit(f"--copy {f} would overwrite the generated {f}")
        if f in seen:
            sys.exit(f"--copy lists {f} twice")
        seen.add(f)
        if not os.path.isfile(os.path.join(args.ref, f)):
            sys.exit(f"--copy: {os.path.join(args.ref, f)} not found")

    def copy_into(d):
        for f in copies:  # same relative path as in REF
            dest = os.path.join(d, f)
            os.makedirs(os.path.dirname(dest) or d, exist_ok=True)
            shutil.copy2(os.path.join(args.ref, f), dest)
    text = open(inp).read()
    common = {"IO.Coordinates": fdf_quote(coord_name), "Process.Coordinates": None}
    run_text = set_keys(text, dict(common, **{"Process.Job": "pol", "Process.BerryDirection": "0"}))

    try:
        os.makedirs(args.out)
    except FileExistsError:
        sys.exit(f"{args.out} exists; choose a new directory")
    runs = []

    def make_run(name, new_atoms):
        d = os.path.join(args.out, name)
        os.makedirs(d)
        copy_into(d)  # dependencies first, generated files last
        write_coords(os.path.join(d, coord_name), cell, new_atoms)
        with open(os.path.join(d, "Conquest_input"), "w") as fh:
            fh.write(run_text)
        runs.append(name)

    def check_step(name, i, b, s):
        """The displaced file must differ from the reference by s*delta bohr along b for atom i only."""
        _, ref_atoms = read_coords(os.path.join(args.out, "ref", coord_name))
        _, new_atoms = read_coords(os.path.join(args.out, name, coord_name))
        for j, (p, q) in enumerate(zip(ref_atoms, new_atoms)):
            df = [q[c] - p[c] for c in range(3)]
            if frac:  # fractional change -> Cartesian, r = sum_k f_k a_k (rows a_k of cell)
                df = [sum(df[k] * cell[k][c] for k in range(3)) for c in range(3)]
            for c in range(3):
                d = df[c] / to_file
                expect = s * args.delta if (j == i - 1 and c == b) else 0.0
                if abs(d - expect) > 1e-8 * max(1.0, args.delta):
                    sys.exit(f"Internal check failed for {name}: atom {j + 1} coordinate {c + 1} "
                             f"moved by {d} bohr, expected {expect}")

    make_run("ref", [list(a) for a in atoms])
    signs = [(+1, "p")] if args.one_sided else [(+1, "p"), (-1, "m")]
    for i in selection:
        for b, axis in enumerate("xyz"):
            for s, tag in signs:
                new = [list(a) for a in atoms]
                step = s * args.delta * to_file  # in file distance units
                if frac:
                    if is_diagonal(cell):
                        new[i - 1][b] += step / cell[b][b]
                    else:
                        for j in range(3):
                            new[i - 1][j] += step * frac_step[b][j]
                else:
                    new[i - 1][b] += step
                name = f"a{i:04d}_{axis}_{tag}"
                make_run(name, new)
                check_step(name, i, b, s)

    copy_into(args.out)
    write_coords(os.path.join(args.out, coord_name), cell, atoms)
    bec_text = set_keys(text, dict(common, **{"Process.Job": "bec"}),
                        {"Process.PolarisationRuns": runs})
    with open(os.path.join(args.out, "Conquest_input"), "w") as fh:
        fh.write(bec_text)
    print(f"Created {len(runs)} run directories in {args.out} (delta = {args.delta} bohr);")
    print("run Conquest and PostProcessCQ in each, then PostProcessCQ in " + args.out)


if __name__ == "__main__":
    main()
