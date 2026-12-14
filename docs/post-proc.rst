.. _post-proc:

===============================
Post-processing CONQUEST output
===============================

.. _pp_intro:

Introduction
++++++++++++

The utility ``PostProcessCQ`` allows users to post-process the output
of a CONQUEST calculation, to produce structure files, densities of
states, and charge density, band
densities and STM images as CUBE
files (which can be read by the freely available `VESTA
<https://jp-minerals.org/vesta/en/>`_ code).

There are a number of different analyses which can be performed:
coordinate conversion (to formats which can be plotted); conversion of
total charge density to CUBE file format; production of band-resolved
(optionally k-point resolved) densities in CUBE file format; simple
Tersoff-Hamann STM simulation; calculation of densities of states,
including projected DOS; and Berry-phase polarisation, mode effective
charges and Born effective charges (:ref:`pp_berry`).  You should ensure that all the files
produced during the CONQUEST run are available for the post-processing
(including ``eigenvalues.dat``, ``chden.NNN``, ``make_blk.dat`` or
``hilbert_make_blk.dat`` and ``ProcessNNNNNNNWF.dat`` and
``ProcessSijNNNNNNNWF.dat`` as applicable) as well as the input files.

**Note** that the utility reads the ``Conquest_input`` file, taking some
flags from the CONQUEST run that generated the output, and some
utility-specific flags that are detailed below.

Projected DOS, band density and STM simulation are available for calculations
using primitive PAOs or multi-site support functions (MSSFs), but not for
calculations using blip functions.

Go to :ref:`top <post-proc>`.

.. _pp_coord:

Coordinate conversion
+++++++++++++++++++++

Set ``Process.Job coo`` to output a coordinate file for further
processing or plotting.  The utility will read the file specified by
``Process.Coordinates`` (which defaults to the file specified by
``IO.Coordinates``).  The output format is selected by specifying the
``Process.CoordFormat`` tag.  The default output format is XYZ (which
adds a ``.xyz`` suffix to the file name) using ``xyz``.  The CASTEP
``.cell`` output format can also be selected using ``cell``.  We plan to
expand this conversion to other formats in the future.

**Note** that for a structural relaxation or molecular dynamics
calculation, if you do not specify ``Process.Coordinates`` then the
``IO.Coordinates`` file, which will be converted, will be the *input*
structure, not the output structure.  Parameters that can be set are:

::

   Process.Coordinates string (default: IO.Coordinates value)
   Process.CoordFormat string (default: xyz; options: xyz, cell)

Go to :ref:`top <post-proc>`.

.. _pp_charge:

Charge density
++++++++++++++

Setting ``Process.Job`` to ``cha``, ``chg`` or ``den`` will convert
the files ``chden.NNN`` which are written by CONQUEST to a cube file.
The processing will use the files ``chden.NNN``, ``Conquest_input``
and ``hilbert_make_blk.dat`` or ``raster_make_blk.dat``.  Parameters
that can be set include:

::

   Process.ChargeStub string (default: chden)

The ChargeStub simply defines the filename which will be read, and
used for output.

**Note** that to output the ``chden.NNN`` files from CONQUEST, you must
set the flag ``IO.DumpChargeDensity T`` in the CONQUEST run.

Go to :ref:`top <post-proc>`.

.. _pp_band_dens:

Band density
++++++++++++

Setting ``Process.Job`` to ``ban`` produces band densities from wave
function coefficients output by CONQUEST. The non-self-consistent,
dense k-mesh run must read in a well-converged charge density and
must have the following tag set:

::

   IO.outputWF T

By default, *all* bands will be produced. Restricting the set of 
bands whose coefficients are output can be done with 
either an energy range:

::

   IO.WFRangeRelative T/F
   IO.min_wf_E real (Ha)
   IO.max_wf_E real (Ha)

or with a list of bands:

::

   IO.maxnoWF n

   %block WaveFunctionsOut
   n entries, each a band number
   %endblock

The wavefunction range can be relative to the Fermi level
(``IO.WFRangeRelative T``) otherwise it is absolute.  Either of these
will produce a file containing all eigenvalues at all k-points
(``eigenvalues.dat``) and a series of files containing the
wavefunction expansion coefficients for the selected bands
(``ProcessNNNNNNNWF.dat``).  These files are output as binary
(unformatted) by default (this can be changed by setting
``IO.MatrixFile.BinaryFormat F`` before the CONQUEST run) and will be
read using the same format (it is important to check this!).

From these wavefunction coefficient files, band densities can be
produced in post-processing, using similar tags; either a range:

::

   Process.min_wf_E real (Ha)
   Process.max_wf_E real (Ha)
   Process.WFRangeRelative T/F

or an explicit list of bands:

::

   Process.noWF n

   %block WaveFunctionsProcess
   n entries, each a band number
   %endblock

Note that the bands to be processed must be a subset of the bands
output by CONQUEST.  The bands can be output summed over k-points, or
at individual k-points, by setting ``Process.outputWF_by_kpoint`` to
``F`` or ``T`` respectively.

The output log from post-processing will contain lines of the form 
``"Integral of band n with energy E, is <float>"`` (``Process.outputWF_by_kpoint T``)
or ``"Integral of band n at kp N is <float>"``. 
A sufficiently converged integral will be around 1.00 for every k-point and band.

Go to :ref:`top <post-proc>`.

.. _pp_STM:

Tersoff-Hamann STM simulation
+++++++++++++++++++++++++++++

Setting ``Process.Job ter`` will use a very simple Tersoff-Hamann
approach to STM simulation, summing over band densities between the
Fermi level and the bias voltage (this is often surprisingly
accurate).  The following parameters can be set:

::

   STM.BiasVoltage    real (eV)
   STM.FermiOffset    real (eV)
   Process.MinZ       real (Bohr)
   Process.MaxZ       real (Bohr)
   Process.RootFile   string (default: STM)

The ``FermiOffset`` tag allows the user to shift the Fermi level (to simulate
charging or an external field).  The height of the simulation cell
in which the STM image is calculated is set by the ``MinZ`` and
``MaxZ`` tags, and the filename by the ``RootFile`` tag.

Go to :ref:`top <post-proc>`.

.. _pp_DOS:

Density of states (DOS)
+++++++++++++++++++++++

Setting ``Process.Job dos`` will produce a total density of states
(DOS) for the system, using the ``eigenvalues.dat`` file output by a
CONQUEST diagonalisation calculation.  The following parameters can be set:

::

   Process.min_DOS_E       real    (Ha, default lowest eigenvalue)
   Process.max_DOS_E       real    (Ha, default highest eigenvalue)
   Process.WFRangeRelative T/F
   Process.sigma_DOS       real    (Ha, default 0.001)
   Process.n_DOS           integer (default 1001)

The limits for the DOS are set by the first two parameters (note that
CONQUEST will output all eigenvalues).  These limits can be given as
absolute energies, or relative to the Fermi level, depending on whether
``WFRangeRelative`` is set to ``F`` or ``T`` respectively.
The broadening applied to each state is set by
``sigma_DOS``, while the number of bins is set by ``n_DOS``.  The
integrated DOS is also calculated; the user can choose whether this
is the total integrated DOS (i.e. from the lowest eigenvalue,
regardless of the lower limit for DOS) or just the local integrated
DOS (i.e. over the interval specified for the DOS) by setting
``Process.TotalIntegratedDOS`` to ``T`` or ``F``, respectively.

If the user does not specify limits on the DOS, then the range will
be expanded slightly so that the broadened peaks fit completely within
the DOS range.  This behaviour can be controlled with an additional
parameter ``Process.ExpandRange T/F`` (the default behaviour is false
if the user sets any limits, otherwise true).

We recommend that, for accurate DOS, CONQUEST should be run
non-self-consistently with a very high k-point density, after reading
in a well-converged input charge density: set ``minE.SelfConsistent
F`` and ``General.LoadRho T`` (which will require that the converged
charge density is written out by CONQUEST by setting ``IO.DumpChargeDensity T``).

Go to :ref:`top <post-proc>`.

.. _pp_pDOS:

Atom-projected DOS
++++++++++++++++++

Setting ``Process.Job pdos`` will produce a total density of states as
above, as well as the density of states projected onto the individual
atoms.  Given support functions :math:`\phi_{i\alpha}(\mathbf{r})`
which are the basis functions of the Kohn-Sham eigenstates
:math:`\psi_{n}(\mathbf{r}) = \sum_{i\alpha}
c^{n}_{i\alpha}\phi_{i\alpha}(\mathbf{r})`, then the projection of a
given state, :math:`n`, onto an atom :math:`i` can be written as
:math:`\sum_{\alpha j\beta} c^{n}_{i\alpha}
S_{i\alpha,j\beta}c^{n\mathbf{k}}_{j\beta}`.  The projected DOS is
constructed using these projections.

For calculations using :ref:`pseudo-atomic orbitals (PAOs) <basis_paos>`,
either directly or through :ref:`multi-site support functions <basis_mssf>`,
the atom-projected DOS can be further resolved by angular momentum (either
just :math:`l` or both :math:`l` and :math:`m`).  For MSSF calculations,
CONQUEST outputs the required coefficients in the underlying PAO basis.
Projected-DOS post-processing is not available for calculations using
:ref:`blip functions <basis_blips>`.  To output the necessary coefficients,
a static diagonalisation calculation must be performed with:

::

   IO.write_proj_DOS T

As for the DOS, very high Brillouin zone sampling is required for
accurate projected DOS, which is most efficiently generated using a
converged charge density and a non-self-consistent calculation with
much higher k-point density.  CONQUEST will produce the wavefunction
files (``ProcessNNNNNNNWF.dat`` and ``ProcessSijNNNNNNNWF.dat``) as
binary (unformatted) by default (change using the flag
``IO.MatrixFile.BinaryFormat F``).

Once the files have been generated by CONQUEST, the output can be
processed by setting the output tag:

::

   Process.Job pdos

This is all that is needed for the simplest output.  The number of
bins and smearing of the peaks can be set using:

::

   Process.sigma_DOS 0.002
   Process.n_DOS 10001

To resolve the DOS by angular momentum as well as by atom, then the
following flags can be set:

::

   Process.pDOS_l_resolved T
   Process.pDOS_lm_resolved T

Note that only one of these is needed, depending on what level of
resolution is required.  Angular-momentum resolution is available for both
primitive-PAO and MSSF calculations, but not for calculations using blip
functions.

The energy range for the projected DOS can
also be specified:

::

   Process.min_DOS_E -0.35
   Process.max_DOS_E  0.35
   Process.WFRangeRelative T

where the final tag specifies that the limits on the DOS are given
relative to the Fermi level.

If you only want to produce pDOS for a few atoms, then you can set
the  variable ``Process.n_atoms_pDOS`` and list the atoms you want
in the block ``pDOS_atoms``:

::

   Process.n_atoms_pDOS 2
   %block pDOS_atoms
   1
   12
   %endblock

Go to :ref:`top <post-proc>`.


Rotated pDOS
------------

CONQUEST, by default, projects the orbitals along the simulation cell axes. Sometimes it is convenient to be able to project onto a coordinate system defined by an atom's local environment, e.g. bonds, to facilitate chemical analysis. CONQUEST supports rotating the wavefunction coefficients either by inputting the basis of the final coordinate system, using the algorithms described by Maintz *et al.* and Romanowski *et al.* :cite:`pp-maintz2016,pp-romanowski2008`, or by supplying active Euler angles in the extrinsic :math:`zyz` convention.

There are four operating modes:

#. Supply a set of axes to apply to a set of (or all) atoms (mode 0)
#. Supply 3 Euler angles to apply to a set of (or all) atoms (mode 1)
#. Supply specific atoms and information about their neighbours to construct local axes for each atom (mode 2)
#. Supply specific atoms each with a rotation axis and angle (mode 3)


To enable any form of pDOS rotation, the flag ``Process.RotatePDOS T`` must be set in ``Conquest_input``. It defaults to ``F``, which will use the standard projection onto the simulation cell axes.

To use mode 0, have the following snippet in ``Conquest_input``:
::

   Process.RotatePDOS T (default: F)
   Process.RotatePDOSMode 0 (default)
   %block pDOSAxes
   x1 y1 z1 ! new x
   x2 y2 z2 ! new y
   x3 y3 z3 ! new z
   %endblock
   Process.n_atoms_pDOS 2
   %block pDOS_atoms
   1
   12
   %endblock

The above snippet says to use the user-input axes defined in the ``pDOSAxes`` block. The first line defines the new :math:`x` direction along vector :math:`(x_1, y_1, z_1)`, then :math:`y` along :math:`(x_2, y_2, z_2)` and :math:`z` along :math:`(x_3, y_3, z_3)`. In this mode, all atoms will have this rotation applied to them by default. The ``pDOS_atoms`` block states which of these are written out to disk. The code will abort if the vectors provided do not form a right-handed coordinate system, or if the vectors are not orthogonal. It is recommended to supply the directions as vectors of integers - the code will take care of normalisation.

If Euler angles are desired, set ``Process.RotatePDOSMode 1`` and in ``Conquest_input`` use the following lines:

::

   Process.RotatePDOS T
   Process.RotatePDOSMode 1
   Process.RotatePDOS.NumAtoms int (required)
   Process.RotatePDOSAngle deg (default: deg, optional: rad)
   %block pDOSEuler
   A alpha beta gamma !n entries, equal to Process.RotatePDOS.NumAtoms
   %endblock pDOSEuler


Here, ``A`` is the atom number to assign the Euler angles to. The default angle
unit is degrees (``Process.RotatePDOSAngle deg``), and units cannot be mixed. In
the extrinsic :math:`zyz` convention, three consecutive rotations happen about
a fixed set of coordinates, i.e. the CONQUEST simulation-cell axes (CONQUEST
only supports orthorhombic cells): first about the :math:`z` axis by
:math:`\gamma`, then the :math:`y` axis by :math:`\beta`, and then the
:math:`z` axis by :math:`\alpha`, in a right-handed sense (looking down any of
the axes towards the origin, the positive direction of rotation is
anticlockwise).

Determining local axes is possible depending on local geometries.

::

   Process.RotatePDOS T
   Process.RotatePDOSMode 2
   Process.RotatePDOS.NumAtoms int (required)
   %block pDOSNeighbours
   A B C D  !n entries, same number as in Process.RotatePDOS.NumAtoms
   %endblock pDOSNeighbours

where ``A``, ``B``, ``C``, ``D`` are integers with different conditions:

* ``A``: the atom number to perform the rotation for
* ``B``: if it is ``0``, assume square planar geometry; if ``1``, assume octahedral. This controls nearest-neighbour searching for the nearest four or six neighbours, respectively.
* ``C``: if ``-1``, set the principal direction along the shortest bond. If ``0``, set along the longest bond. If it is a positive integer, it is interpreted as an atom number which must be a neighbour of the atom specified in ``A``. All runs will output the atom neighbours, so setting this to ``0`` or ``-1`` as a first run is recommended unless the neighbours are known beforehand
* ``D``: if ``0``, the second direction is chosen by the bond which changes the least under projection to the plane defined by the bond vector calculated from the neighbour specified in ``C``. If  ``D`` is a positive integer, then it is interpreted as an atom number which must be a neighbour of the atom specified in ``A``. A warning will be displayed if the direction towards neighbour ``D`` is determined to deviate significantly away from orthogonal.


If the rotation axis and angle are known beforehand, using mode 3 can be convenient.

::

   Process.RotatePDOS T
   Process.RotatePDOSMode 3
   Process.RotatePDOS.NumAtoms int (required)
   %block pDOSAxisAngle
   atom_number x y z angle  !n entries, same number as in Process.RotatePDOS.NumAtoms
   %endblock

The atom number that this defines a local axis for must be specified. Then it is followed by three floats specifying the rotation axis in the basis of the simulation cell coordinate system. Finally, this is followed by a rotation angle which is positive when looking down the rotation axis and rotating anticlockwise.

For modes 1, 2 and 3, setting the block ``pDOS_atoms`` is optional since only the specified atoms will be rotated whilst the rest will be in the simulation cell axes.

For users interested in verbose output, set ``Process.RotatePDOSDebug T`` (default ``F``) in ``Conquest_input`` which will output detailed information about rotation matrices and orbital weights.

Go to :ref:`top <post-proc>`.

.. _pp_band_str:

Band structure
++++++++++++++

The band structure of a material can be generated by CONQUEST by performing
a non-self-consistent calculation, after reading a well-converged charge density:
set ``minE.SelfConsistent F`` and ``General.LoadRho T`` (remember that to write
a converged charge density from CONQUEST you set ``IO.DumpChargeDensity T``).
The k-points required can be specified as lines of points in k-space. With
``Diag.MPMesh F``, setting ``Diag.KspaceLines T`` enables this, while the number of lines
(e.g. Gamma to L; L to X; would be two lines) is set with ``Diag.NumKptLines``
and the number of points along a line with ``Diag.NumKpts``.  The k-point lines
themselves are set with a block labelled ``Diag.KpointLines`` which should have
two entries (starting and finishing k-points) for each k-point line.
(In constructing the k-point list, CONQUEST will automatically remove any duplicate
points, so that the output can be plotted smoothly.)  So to create
a bandstructure from X-:math:`\Gamma`-L-X (3 lines: X-:math:`\Gamma`; :math:`\Gamma`-L;
L-X) with 11 points in each line, you would use the following input:

::

   Diag.KspaceLines T
   Diag.NumKptLines 3
   Diag.NumKpts 11
   %block Diag.KpointLines
   0.5 0.0 0.0
   0.0 0.0 0.0
   0.0 0.0 0.0
   0.5 0.5 0.5
   0.5 0.5 0.5
   0.5 0.0 0.0
   %endblock

After running CONQUEST, setting ``Process.Job bst`` and running the post-processing
will read the resulting
``eigenvalues.dat`` file, and produce a file ``BandStructure.dat``.  The x-axis will
be the k-point index by default, but specifying ``Process.BandStrucAxis`` (taking
value ``n`` for index, ``x``, ``y`` or ``z`` for a single direction in k-space,
or ``a`` to give all k-point coordinates) will allow you to control this.  Limits
on the energies to select the bands produced can be set
with ``Process.min_DOS_E`` and ``Process.max_DOS_E``.

Go to :ref:`top <post-proc>`.

.. _pp_berry:

Berry-phase polarisation and Born effective charges
+++++++++++++++++++++++++++++++++++++++++++++++++++

``PostProcessCQ`` can calculate the macroscopic polarisation of an
insulator from the Berry phase of the occupied Bloch states on strings
of k-points (the method of King-Smith and Vanderbilt
:cite:`pp-KingSmith:1993aa`), and from several such calculations the
change of polarisation between structures, the mode effective charge of
a distortion and the Born effective charge (BEC) tensors.  Unlike the
Resta approach in CONQUEST itself (see :ref:`es_pol`), which needs a
large cell and :math:`\Gamma`-point sampling, this works with the
primitive cell and a Monkhorst-Pack mesh.  To calculate Born effective
charges, start with the :ref:`step-by-step guide <pp_bec_steps>`.

The polarisation is :math:`\mathbf{P} = \mathbf{P}_{ion} + \mathbf{P}_{el}`
with :math:`\mathbf{P}_{ion} = \frac{e}{\Omega}\sum_\kappa Z_\kappa \mathbf{r}_\kappa`
and, along each cell vector :math:`\mathbf{a}_\alpha`,

.. math::
   P_{el,\alpha} = -\frac{f e}{\Omega} \frac{\bar{\phi}_\alpha}{2\pi} a_\alpha, \qquad
   \phi_\alpha(\mathbf{k}_\perp) = -\mathrm{Im}\ln \prod_{j=0}^{J-1}
   \det \langle u_{m\mathbf{k}_j} \vert u_{n\mathbf{k}_{j+1}} \rangle

where :math:`f` is 2 without spin polarisation (1 per spin channel
otherwise), the product runs over the :math:`J` k-points of a string
along :math:`\mathbf{b}_\alpha`, and :math:`\bar{\phi}_\alpha` is the
average over the strings.  Before averaging, the string phases (each known
modulo :math:`2\pi`) are put on one branch by following neighbouring
strings across the :math:`\mathbf{k}_\perp` mesh; if neighbouring
strings, including the periodic neighbours, still differ by half a turn
no common branch exists and the polarisation along that direction is
reported as undetermined.  A large change between neighbouring strings
(more than a quarter turn) gives a warning: increase the mesh normal to
the direction.  The overlaps are calculated on the real-space
integration grid from the wavefunction coefficients written by CONQUEST.
The polarisation is defined only modulo the quantum
:math:`e\mathbf{a}_\alpha/\Omega`, and only *differences* between
structures with the same cell are physical.

**Limitations:** orthorhombic cells (a cell with off-diagonal components,
or PDB angles other than 90 degrees, is rejected); insulators; primitive
PAO basis sets: the job stops for ``Basis.BasisSet blips`` (the
coefficients are not on the PAOs) and for ``Basis.MultisiteSF T``
(CONQUEST writes MSSF wavefunctions in the PAO basis, but this has not
been tested); collinear spin with at least one occupied band in each
spin channel (a fully polarised insulator with an empty channel is not
supported).  PAOs with angular momentum above 3 are refused.  Spin
polarisation and a mesh that is not Gamma-centred have been run only in one
small test (triplet O\ :sub:`2`), without a reference value to compare
with; all other validation used primitive PAOs, no spin and
``Diag.GammaCentred T``.  The
method needs a gapped, fully occupied manifold: ``PostProcessCQ`` checks
that the same number of bands lies below the Fermi level at every
k-point and that the electron count matches, and warns for a small gap.
It also compares the occupations in ``eigenvalues.dat`` with 1 for the
occupied and 0 for the empty bands: a difference above 0.01 stops the job
(a warning only, if ``Process.BerryNumOccupied`` is set), and a smaller
one that shows in the four decimals of the file gives a warning, as do
files without occupations.  Use a gap that is
large compared with the smearing.  ``PostProcessCQ`` runs these
jobs serially and stops if started on more than one MPI process: start
one process per structure.  It does not check that the SCF converged:
check ``Conquest_out`` of every run, in particular in a finite-difference
campaign, where one unconverged run spoils a whole column.

**The CONQUEST run** must be a static diagonalisation on a
Monkhorst-Pack mesh (``Diag.MPMesh T``) that writes the coefficients of
all occupied bands.  Use the list form of the wavefunction output, with
``N_occ`` the number of occupied bands (half the number of valence
electrons without spin):

::

   AtomMove.TypeOfRun static
   DM.SolutionMethod diagon
   Diag.MPMesh T
   Diag.GammaCentred T
   Diag.MPMeshX 4
   Diag.MPMeshY 4
   Diag.MPMeshZ 4
   IO.outputWF T
   IO.maxnoWF N_occ
   %block WaveFunctionsOut
   1
   2
   ...
   N_occ
   %endblock

Converge the SCF tightly (e.g. ``minE.SCTolerance 1e-8``); the
polarisation converges with the number of k-points along each string,
which should be checked.  The mesh may be reduced by time reversal (as
CONQUEST does): the missing points are reconstructed.

Polarisation of one structure
-----------------------------

Set ``Process.Job pol`` and run ``PostProcessCQ`` in the directory of
the CONQUEST run (it needs ``Conquest_input``, the coordinates, the ion
files, ``eigenvalues.dat``, ``hilbert_make_blk.dat`` or
``raster_make_blk.dat`` and ``ProcessNNNNNNNWF.dat``).  For each
direction it prints the phase of every string, the electronic, ionic and
total polarisation (in e/bohr\ :sup:`2`, C/m\ :sup:`2` and
:math:`\mu`\ C/cm\ :sup:`2`), the quantum, and the total reduced modulo
the quantum.  The string phases are written to ``BerryPolarisation.dat``
for the jobs below.

::

   Process.BerryDirection int (default: 0, all three; 1, 2 or 3 for x, y or z)
   Process.BerryNumOccupied int (default: 0, count bands below Ef; if set, it is used even when the count changes with k)
   Process.BerryNumOccupiedDown int (default: Process.BerryNumOccupied)
   Process.BerryFile string (default: BerryPolarisation.dat)
   Process.BerryTableMB real (default: 4000; largest memory for storing PAOs on the grid)
   Process.BerryMaxMemoryMB real (default: 0, no check; stop if the estimated memory is larger)
   Process.BerryOverlap string (default: grid; or matrix, expand, analytic)
   Process.BerryCheckMatrices boolean (default: F; analytic: compare S and X with grid integrals)
   Process.BerryOrthoTolerance real (default: 1e-4; largest deviation from orthonormal bands accepted, see below)

``Process.BerryOverlap`` chooses how the overlaps between neighbouring
k-points are calculated.  ``grid`` builds the occupied wavefunctions on
the integration grid.  ``matrix`` and ``expand`` work in the PAO basis:
two-centre matrices between the PAOs of every pair of atoms (and lattice
image) are integrated once on the grid, and each overlap is then
:math:`M = C_{\mathbf{k}}^\dagger A\, C_{\mathbf{k}+\Delta\mathbf{k}}`
with small matrices only.  ``matrix`` uses
:math:`\langle\phi_\nu|e^{-i\Delta\mathbf{k}\cdot(\mathbf{r}-\mathbf{R}_m)}|\phi_\mu\rangle`
(:math:`\mathbf{R}_m` the midpoint of the two orbitals) and gives the
same phases as ``grid``; ``expand`` uses its first-order expansion with
the overlap and position matrices, Eq. (85) of Soler et al., J. Phys.:
Condens. Matter 14, 2745 (2002), whose error decreases as the strings
are sampled more finely.  Both need the PAO tables to fit in
``Process.BerryTableMB``.  ``analytic`` is ``expand`` with the overlap
and position matrices calculated as two-centre integrals (Fourier-Bessel
transforms of the PAOs and real-harmonic coupling coefficients), without
the real-space integration of the matrices and without the PAO tables
(the block file is still read); the wavefunction coefficients still come
from the CONQUEST run on its grid.  Its k grid (0.05/bohr) is refined
when pair distances exceed 20 bohr (PAO cutoffs above 10 bohr); it has
been checked against the grid only for cutoffs up to 8.1 bohr.  The matrices
are stored as one block per pair of atoms and lattice image in range.
The route is recorded in ``BerryPolarisation.dat`` (data file format 3,
where it is required; format 1 files are still read, format 2 belongs to
the general-cell branch and is refused), and ``dpo`` and ``bec`` refuse
to combine different routes; format 1 files without a route give a
warning.  In a BaTiO\ :sub:`3` test the error of the expansion fell
about as the inverse square of the points per string (0.009 e at 8,
0.002 e at 16 points).  With the expansion ``|det M|`` is closer to 1
than with ``grid`` or ``matrix`` (it can exceed 1) and is not a measure
of mesh quality, so the small-overlap warning is given for ``grid`` and
``matrix`` only.  These options are experimental: serial, orthorhombic
cells, primitive PAOs, tested on one
system with angular momenta up to 2 (and run once with spin, see above).

The memory estimate is printed before the calculation and checked
against ``Process.BerryMaxMemoryMB`` at each large allocation:

* all routes: the coefficients read, and for the orthonormality check
  described below the radial tables, pair lookup (atoms squared times
  lattice images, 4 bytes each) and pair blocks of the analytic overlap
  matrix and its product with the coefficients (freed afterwards, except
  for ``analytic``, which uses the matrices).  In a small cell this can be
  more than the rest of a ``grid`` calculation needs;
* ``grid``: four arrays of the occupied wavefunctions on the grid (16
  bytes per band and grid point each), which grow as the number of bands
  times the number of grid points, so large cells need a lot of memory;
* ``grid``, ``matrix``, ``expand`` and a ``Process.BerryCheckMatrices``
  check: the PAO tables at their actual size, built only if they fit in
  ``Process.BerryTableMB`` and in what ``Process.BerryMaxMemoryMB`` leaves
  (otherwise ``grid`` evaluates the PAOs for each k-point, and ``matrix``
  and ``expand`` stop);
* ``matrix``, ``expand``, ``analytic``: the pair blocks, a pair lookup
  (atoms squared times lattice images), a dense link matrix (basis size
  squared) and coefficient work arrays;
* ``analytic``: the radial tables of the two-centre integrals (32 MB for
  BaTiO\ :sub:`3` with DZP; they grow as the square of the number of
  radial functions).

A data file left by an earlier run is deleted as soon as the input is
loaded, before the checks that can stop the job (``bec`` likewise deletes
``BEC_extended.xyz`` and ``BEC_tensors.json``); if ``Process.BerryFile``
names an existing file that is not a Berry-phase data file, the job
stops instead.  Data-file records are separated by spaces only: ``/``,
``*`` and ``,`` are refused, the strings must be those of the mesh, in
order, and only blank and comment lines may follow the ``End`` line.

The wavefunction files, ``eigenvalues.dat`` and the coordinates must come
from the same CONQUEST run.  The job stops if the eigenvalue stored with a
band differs from ``eigenvalues.dat`` by more than 1e-8 Ha, if an atom is
missing or repeated, if a number is not finite, or if the occupied bands
are not orthonormal at some k-point with the overlap matrix :math:`S` of
the coordinates and PAOs read: the largest eigenvalue (in magnitude) of
:math:`C^\dagger S C - 1` is printed and must not exceed
``Process.BerryOrthoTolerance``.  The last test finds files of another
structure even when the eigenvalues agree, as for displacements
:math:`\pm\delta` from a centre of inversion.  In tests it was below
2e-5 for matching files and 3e-3 or more when one atom was 0.02 bohr away
from its position in the CONQUEST run (BaTiO\ :sub:`3` with 5, 40 and 135
atoms; it did not fall between 40 and 135).
It grows in proportion to the displacement, so differences below about
0.001 bohr are not found, and a shift of all atoms together is not either.
Files from a run with the same coordinates and PAOs but other
settings (e.g. functional or SCF) are not all recognised: do not
mix the files of different runs.  The job also stops when an input file is
missing or no band lies in the window written out.  Fatal input errors
give a non-zero exit status.

Polarisation change and mode effective charge
---------------------------------------------

With ``Process.Job dpo``, ``PostProcessCQ`` reads the data files of the
structures listed (one directory per line, the reference first) in the
block ``Process.PolarisationRuns`` and accumulates the change of
polarisation from each structure to the next, taking the change of each
string's phase on the branch nearest zero.  For a large distortion,
list intermediate structures (e.g. :math:`\lambda = 0, 0.25, \ldots, 1`)
so that each step stays well inside half a quantum; a warning is given
when it does not.  The warning cannot catch every wrong branch: a change
close to a whole turn wraps to a small one, so small steps along an
insulating path are a precondition, not something the code can prove.
All structures must have the same cell, atoms, species and ionic
charges, spin treatment, k-point mesh, mesh shift and overlap route;
otherwise the job stops.  The species are also checked against the
``Conquest_input`` and ion files of the directory where ``dpo`` or
``bec`` runs, which give the labels in the output: the ionic charges
must match, and the labels too where the data files record them
(``SpeciesLabels``, written from 2026-12-01).  The ionic part uses minimum-image displacements.  From
the total change :math:`\Delta\mathbf{P}` and displacement
:math:`\Delta\mathbf{u}` the mode effective charge is

.. math::
   Z^*_{mode,\alpha} = \frac{\Omega}{e}\frac{\Delta P_\alpha}{\vert\Delta\mathbf{u}\vert}, \qquad
   \vert\Delta\mathbf{u}\vert = \Big(\sum_\kappa \vert \Delta\mathbf{u}_\kappa\vert^2\Big)^{1/2}

in units of e.  Components along directions without Berry-phase data are
printed as ``n/a``, and the norm is then that of the known components
only.  This is the finite-difference response of the chosen distortion,
normalised by its length; it equals the projection of the Born effective
charges onto the distortion only in the linear limit, and it is not a
mass-weighted phonon mode charge.  One collective distortion gives three
numbers and cannot determine the Born effective charges of the
individual atoms.

::

   %block Process.PolarisationRuns
   ref
   lambda_0.5
   lambda_1.0
   %endblock

Born effective charges
----------------------

.. _pp_bec_steps:

**Step by step.**  The tensors come from one reference structure and, for
every atom and Cartesian direction, two runs with that atom moved by
:math:`\pm\delta`: :math:`6N+1` CONQUEST runs for :math:`N` atoms.

1. *Reference run.*  Make a directory, here ``ref_dir``, with the relaxed
   structure: ``Conquest_input``, the coordinates and the ion files.  Use
   the settings given above under "The CONQUEST run" (static,
   diagonalisation, Monkhorst-Pack mesh, all occupied bands written, tight
   SCF).  Run CONQUEST there, then ``PostProcessCQ`` with ``Process.Job
   pol``, and check that the SCF converged, that the number of occupied
   bands is right and that the gap is open.
2. *Create the displaced runs.*  In ``ref_dir``, replace ``Process.Job
   pol`` by::

      Process.Job dis
      Process.BECDelta 0.02

   and run ``PostProcessCQ`` again (one process).  It only writes input
   files and does not start CONQUEST.  This makes the new directory
   ``ref_dir/bec`` with ``ref`` (undisplaced) and
   two directories for each atom and direction, e.g. ``a0001_x_p`` and
   ``a0001_x_m`` for atom 1 moved by :math:`+\delta` and :math:`-\delta`
   along x (:math:`\delta` in bohr).  Each is ready to run.
3. *Run CONQUEST, then PostProcessCQ* (one process, ``Process.Job pol`` is
   already set) in ``ref`` and in every ``a*`` directory.
4. *Combine:* run ``PostProcessCQ`` in ``bec`` itself, whose
   ``Conquest_input`` was written in step 2 with ``Process.Job bec`` and
   the list of runs.  The tensors are printed and written to
   ``BEC_tensors.json`` and ``BEC_extended.xyz`` in ``bec``.

Steps 3 and 4 as a bash script for ``ref_dir`` (save it to a file; it stops at the first
failure, so that step 4 never uses an incomplete set of runs)::

   set -e
   for d in bec/ref bec/a*; do
      (cd "$d"; mpirun Conquest; PostProcessCQ)
   done
   cd bec
   PostProcessCQ

After a failure, delete ``BerryPolarisation.dat`` in the directory
concerned if there is one, since ``bec`` would use it, repeat the
two commands in it and in those after it, and then run step 4.
Finally check that every SCF converged, that the acoustic sum is small, and
the convergence with :math:`\delta` (0.01-0.02 bohr is usually suitable;
compare e.g. :math:`\pm 0.02` and :math:`\pm 0.01` bohr), the k-point mesh
and the SCF.  The rest of this section gives the details.

With ``Process.Job bec``, the runs listed in
``Process.PolarisationRuns`` (the undisplaced reference first) must each
displace one Cartesian coordinate of one atom; the atom and direction
are found from the coordinates.  For each atom and direction the slope
:math:`\partial P_\alpha/\partial u_{\kappa\beta}` is the least-squares
fit through the origin, which is the central difference for a
:math:`\pm\delta` pair of equal size, and

.. math::
   Z^*_{\kappa,\alpha\beta} = \frac{\Omega}{e}\frac{\partial P_\alpha}{\partial u_{\kappa\beta}}

includes the ionic charge.  Runs that move more than one coordinate are
rejected with an explanation, and the job stops if no usable run is
left.  The method of each column is reported as
``C`` (central: displacements with :math:`\sum\delta^3 = 0`, e.g. equal
:math:`\pm\delta`, so that the quadratic response cancels), ``A``
(both signs but asymmetric: first-order accurate), ``F`` (one-sided) or
``-`` (not displaced).  When every atom has been displaced along
x, y and z, the acoustic sum rule :math:`\sum_\kappa Z^*_\kappa` is
reported, and the tensors are written to ``BEC_tensors.json`` (raw and
ASR-corrected, :math:`Z^* - \frac{1}{N}\sum_\kappa Z^*_\kappa`) and
``BEC_extended.xyz`` (extended XYZ with ``born_effective_charges:R:9`` in
row-major order, rows = polarisation, columns = displacement, as used
for SevenNet-Polar training data).  A one-sided set (``F``) also counts
as complete.  If some columns are missing, ``BEC_tensors.json`` has
``"complete": false``, the missing columns are zeros with method ``-``
(not calculated, not zero charges), and no XYZ file is written; output
files from an earlier ``bec`` run in the directory are deleted at the
start, so a failed or incomplete run never leaves an old XYZ file.  For
a charged cell (ionic charge different from the number of electrons) the
ASR does not apply and no ASR-corrected tensors are written; the same
holds when the number of electrons is unknown (data files from early
versions without ``NOcc``).  The header of ``BEC_extended.xyz`` states
``bec_finite_difference=central`` when every column is a central
difference and ``mixed`` otherwise (the method per column is in
``BEC_tensors.json``).

The results depend on the k-point sampling, and the SCF density and the
Berry phase converge differently.  In a test for Z*_zz of Ti in cubic
BaTiO\ :sub:`3` (LDA), the density from an 8x8x8 SCF reproduced the SCF
on each Berry-phase mesh to 2e-4 e, while that from a 4x4x4 SCF was 0.03 e
off; at the 8x8x8 density Z* was 7.518, 7.562 and 7.570 on 8, 16 and 24
point cubic Berry-phase meshes, so it still changed by 0.009 e between
the last two (nothing denser was run).  At the 4x4x4 density, more points
along the strings raised Z* and more strings lowered it, so a cubic
series can look converged when it is not; vary both separately.  Dense Berry-phase meshes
need no new SCF: run the SCF with ``IO.DumpChargeDensity T``, then
CONQUEST again with ``General.LoadRho T`` and ``minE.SelfConsistent F``
*replacing* any existing ``minE.SelfConsistent`` line (CONQUEST uses the
first occurrence of a keyword), the dense ``Diag.MPMesh``, and the same
real-space grid and number of MPI processes; check in ``input.log`` that
``minE.SelfConsistent`` is ``F`` and in ``Conquest_out`` that no SCF
iteration was done.  Then run PostProcessCQ on that run.  In the test,
the band edges printed from such a run on the SCF mesh agreed with the
SCF to 1e-6 Ha (the density file holds about six significant digits).

::

   Process.BECDispTolerance real (default: 1e-5 bohr; smaller changes are ignored)
   Process.BECApplyASR boolean (default: F; ASR-corrected tensors in BEC_extended.xyz)

``Process.Job dis`` (step 2 above) runs in the directory of the reference
calculation and reads these keywords:

::

   Process.BECDelta real (default: 0.02 bohr, whatever the units of the coordinates)
   Process.BECDirectory string (default: bec; the directory to create, which must not exist)
   Process.BECOneSided boolean (default: F; T: only +delta, forward differences)
   %block Process.BECAtoms (default: all atoms; otherwise one atom number per line)

Each run directory gets the coordinates, the ion files of the species and a
``Conquest_input`` that is a copy of the reference one, with
``IO.Coordinates``, ``Process.Job pol`` and ``Process.BerryDirection 0`` set
at the end and their earlier occurrences removed, like the keywords above and
``Process.Coordinates``: CONQUEST and ``PostProcessCQ`` then read the
same structure.  The structure is the one in ``IO.Coordinates``, also
if ``Process.Coordinates`` names another file.  Ion files given with a
full path in ``ChemicalSpeciesLabel`` (``General.PAOFromFiles T``) are not
copied.  Any other file that CONQUEST needs must be copied by hand.
``Process.BerryFile``, if set, must be a plain file name, since each run
needs its own data file.  The job stops before creating anything if the
reference input is not suitable for ``Process.Job pol`` (no Monkhorst-Pack mesh,
no wavefunction output, blips or multi-site support functions, a cell that
is not orthorhombic).

Go to :ref:`top <post-proc>`.

.. bibliography:: references.bib
    :cited:
    :labelprefix: PP
    :keyprefix: pp-
    :style: unsrt
