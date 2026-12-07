#!/usr/local/bin/python3

import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import cumulative_trapezoid
from scipy.signal import correlate
from itertools import product
from math import ceil, pi

bohr2ang = 0.529177249
small = 1.0e-3

def autocorr(x, y=None):
  """Return an unbiased positive-lag auto- or cross-correlation."""
  if y is None:
    y = x
  if len(x) != len(y):
    raise ValueError('correlation inputs must have the same length')
  result = correlate(x, y, mode='full')[len(x)-1:]
  return result/np.arange(len(x), 0, -1)

# 2026/07/29 lu
# Generalized RDF and scaled-coordinate NPT MSD analysis to complete lattice
# matrices and the exact closest periodic image.
def lattice_matrix(cell):
  """Return a nonsingular lattice with one direct vector per row."""
  lattice = np.asarray(cell, dtype=float)
  if lattice.shape == (3,):
    lattice = np.diag(lattice)
  if lattice.shape != (3, 3):
    raise ValueError("cell must contain three lengths or a 3x3 lattice")
  if abs(np.linalg.det(lattice)) < 1.0e-12:
    raise ValueError("cell lattice is singular")
  return lattice

def fractional_mic(fractional, cell, inverse=None):
  """Exact closest lattice image of a fractional displacement."""
  lattice = lattice_matrix(cell)
  fractional = np.asarray(fractional, dtype=float)
  nearest = np.rint(fractional).astype(int)
  shifted = fractional - nearest
  best = shifted @ lattice
  best_sq = np.dot(best, best)
  if inverse is None:
    inverse = np.linalg.inv(lattice)
  lower = np.empty(3, dtype=int)
  upper = np.empty(3, dtype=int)
  for i in range(3):
    coefficient_bound = np.sqrt(best_sq)*np.linalg.norm(inverse[:, i])
    rounding_guard = (
      16.0*np.finfo(float).eps
      * (1.0 + abs(fractional[i]) + coefficient_bound)
    )
    lower[i] = np.ceil(
      fractional[i] - coefficient_bound - rounding_guard).astype(int)
    upper[i] = np.floor(
      fractional[i] + coefficient_bound + rounding_guard).astype(int)
  for translation in product(
      range(lower[0], upper[0] + 1),
      range(lower[1], upper[1] + 1),
      range(lower[2], upper[2] + 1)):
    candidate = (fractional - np.asarray(translation)) @ lattice
    candidate_sq = np.dot(candidate, candidate)
    if candidate_sq < best_sq:
      best = candidate
      best_sq = candidate_sq
  return best

def diff_mic(pos1, pos2, cell, inverse=None):
  """Exact minimum-image Cartesian vector from pos1 to pos2.

  Pass the inverse lattice when calling repeatedly for the same cell.
  """
  lattice = lattice_matrix(cell)
  if inverse is None:
    inverse = np.linalg.inv(lattice)
  fractional = (np.asarray(pos2) - np.asarray(pos1)) @ inverse
  return fractional_mic(fractional, lattice, inverse)

def disp_mic_npt(pos1, pos2, cell1, cell2, reference_cell=None):
  """Scaled-coordinate MIC displacement between variable-cell frames.

  The displacement is taken in fractional coordinates, so the lattice
  basis must be continuous from frame to frame (a re-based, unimodularly
  transformed lattice changes the fractional labels of unchanged atoms).
  """
  lattice1 = lattice_matrix(cell1)
  lattice2 = lattice_matrix(cell2)
  if reference_cell is None:
    reference_cell = 0.5*(lattice1 + lattice2)
  fractional1 = np.asarray(pos1) @ np.linalg.inv(lattice1)
  fractional2 = np.asarray(pos2) @ np.linalg.inv(lattice2)
  return fractional_mic(fractional2 - fractional1, reference_cell)

class Pairdist:
  """Object for computing pair distribution functions"""

  def __init__(self, nat, nspec, rcut, binwidth, species, species_count):
    self.nframes = 0
    self.nat = nat
    self.nspec = nspec
    self.rcut = rcut
    self.binwidth = binwidth
    self.nbins = ceil(rcut/binwidth)
    self.spec_count = species_count
    self.species = species
    self.edges = np.minimum(np.arange(self.nbins+1)*binwidth, rcut)
    self.edges[-1] = rcut
    self.bins = 0.5*(self.edges[:-1] + self.edges[1:])
    self.inv_volume_sum = 0.0
    self.dt = np.zeros((self.nat,self.nat), dtype='float')
    self.freq_total = np.zeros(self.nbins, dtype='int')
    self.freq = np.zeros((self.nbins,self.nspec,self.nspec), dtype='int')
    self.nfac_total = np.zeros(self.nbins, dtype='float')
    self.nfac = np.zeros((self.nbins,self.nspec,self.nspec), dtype='float')
    self.gr_total = np.zeros(self.nbins, dtype='float')
    self.gr = np.zeros((self.nbins,self.nspec,self.nspec), dtype='float')

  def update_rdf(self, frame):
    self.nframes += 1
    cell = lattice_matrix(frame.lat)
    inverse = np.linalg.inv(cell)

    self.volume = abs(np.linalg.det(frame.lat))*bohr2ang**3
    self.rho = float(self.nat)/self.volume
    self.inv_volume_sum += 1.0/self.volume

    for i in range(self.nat):
      for j in range(i+1, self.nat):
        diff = diff_mic(frame.r[i,:], frame.r[j,:], cell, inverse)*bohr2ang
        self.dt[i,j] = np.linalg.norm(diff)
        self.dt[j,i] = np.linalg.norm(diff)
        if self.dt[i,j] < self.rcut:
          ind = np.searchsorted(self.edges, self.dt[i,j], side='right')-1
          self.freq_total[ind] += 2
          if self.nspec > 1:
            ispec, jspec = sorted((int(frame.species[i])-1,
                                   int(frame.species[j])-1))
            if ispec == jspec:
              self.freq[ind, ispec, jspec] += 2
            else:
              self.freq[ind, ispec, jspec] += 1

  def norm_rdf(self):
    """Normalise the RDF"""
    for i in range(self.nbins):
      vshell = 4.0*pi*(self.edges[i+1]**3-self.edges[i]**3)/3.0
      self.nfac_total[i] = (vshell*self.nat*(self.nat-1)*
                            self.inv_volume_sum)
      if self.nspec > 1:
        for ispec in range(self.nspec):
          for jspec in range(self.nspec):
            ni = self.spec_count[ispec+1]
            nj = self.spec_count[jspec+1]
            npairs = ni*(ni-1) if ispec == jspec else ni*nj
            self.nfac[i,ispec,jspec] = (vshell*npairs*
                                        self.inv_volume_sum)
    self.gr_total = np.divide(self.freq_total, self.nfac_total,
                              out=np.zeros_like(self.nfac_total),
                              where=self.nfac_total > 0)
    if self.nspec > 1:
      self.gr = np.divide(self.freq, self.nfac,
                          out=np.zeros_like(self.nfac),
                          where=self.nfac > 0)

  def get_coordination(self):
    """Compute coordination"""
    gxrsq = self.gr_total*self.bins**2
    self.coord_total = np.zeros(self.nbins, dtype='float')
    self.coord_total[1:] = cumulative_trapezoid(gxrsq,self.bins)
    mean_inv_volume = self.inv_volume_sum/self.nframes
    self.coord_total *= 4.*pi*(self.nat-1)*mean_inv_volume
    if self.nspec > 1:
      self.coord = np.zeros((self.nbins,self.nspec,self.nspec), dtype='float')
      for ispec in range(self.nspec):
        for jspec in range(ispec,self.nspec):
          gxrsq = self.gr[:,ispec,jspec]*self.bins**2
          self.coord[1:,ispec,jspec] = cumulative_trapezoid(gxrsq[:], self.bins)
          nneighbours = self.spec_count[jspec+1]
          if ispec == jspec:
            nneighbours -= 1
          self.coord[:,ispec,jspec] *= 4.*pi*nneighbours*mean_inv_volume

  def plot_gr(self):
    plt.figure("RDF")
    filename = "rdf.pdf"
    if (self.nspec > 1):
      fig3, (axl, ax2) = plt.subplots(nrows=2, ncols=1, sharex=True)
    else:
      fig3, axl = plt.subplots()
    axl.minorticks_on()
    axl.grid(visible=True, which='major', axis='x', color='gray', linestyle='-')
    axl.grid(visible=True, which='minor', axis='x', color='gray', linestyle='--')
    axl.grid(visible=True, which='major', axis='y', color='gray', linestyle='-')
    # axl.grid(b=True, which='minor', axis='y', color='gray', linestyle='--')
    axr = axl.twinx()
    axl.set_ylabel("g(r)", color='b')
    axr.set_ylabel("Coordination", color='r')
    axl.plot(self.bins, self.gr_total,'b-', label="total", linewidth=1.0)
    axr.plot(self.bins, self.coord_total, 'r-', label="total", linewidth=1.0)
    plt.xlim((0,self.rcut))
    axl.set_ylim(bottom=0)
    axr.set_ylim(bottom=axl.get_ylim()[0], top=axl.get_ylim()[1]*10.0)
    if self.nspec > 1:
      ax2.minorticks_on()
      ax2.grid(visible=True, which='major', axis='x', color='gray', linestyle='-')
      ax2.grid(visible=True, which='minor', axis='x', color='gray', linestyle='--')
      ax2.grid(visible=True, which='major', axis='y', color='gray', linestyle='-')
      # ax2.grid(b=True, which='minor', axis='y', color='gray', linestyle='--')
      for ispec in range(self.nspec):
        for jspec in range(ispec,self.nspec):
          pair = "{}-{}".format(self.species[ispec+1], self.species[jspec+1])
          ax2.plot(self.bins, self.gr[:,ispec,jspec], label=pair, linewidth=1.0)
      ax2.set_ylim(bottom=0)
      ax2.set_xlabel("r (A)")
      ax2.set_ylabel("partial g(r)")
      ax2.legend(loc="upper right")
    else:
      axl.set_xlabel("r (A)")
    fig3.savefig(filename, bbox_inches='tight')

  def dump_gr(self):
    header_bit = "{0:>16s}"
    rdf_bit = "{0:>16.6f}"
    header_fmt = "{0:>16s}{1:>16s}{2:>16s}"
    rdf_fmt = "{0:>16.6f}{1:>16.6f}{2:>16.6f}"
    filename = "rdf.dat"

    header = header_fmt.format("r (A)", "total", "coordination")
    if self.nspec > 1:
      for ispec in range(self.nspec):
        for jspec in range(ispec,self.nspec):
          pair = "{}-{}".format(self.species[ispec+1], self.species[jspec+1])
          header += header_bit.format(pair)
    header += "\n"

    with open(filename, 'w') as outfile:
      outfile.write(header)
      for i in range(self.nbins):
        rdf_line = rdf_fmt.format(self.bins[i], self.gr_total[i],
                                  self.coord_total[i])
        if self.nspec > 1:
          for ispec in range(self.nspec):
            for jspec in range(ispec,self.nspec):
              rdf_line += rdf_bit.format(self.gr[i,ispec,jspec])
        rdf_line += "\n"
        outfile.write(rdf_line)


  def get_bondlength(self, bondcut, frame, printall):

    bond_tot = np.zeros((self.nspec, self.nspec), dtype=float)
    bondsq_tot = np.zeros((self.nspec, self.nspec), dtype=float)
    bond_avg = np.zeros((self.nspec, self.nspec), dtype=float)
    bond_sd = np.zeros((self.nspec, self.nspec), dtype=float)
    bond_min = np.zeros((self.nspec, self.nspec), dtype=float)
    nbonds = np.zeros((self.nspec, self.nspec), dtype=int)

    bond_min = bondcut
    for i in range(self.nat):
      for j in range(i+1, self.nat):
        s1 = frame.species[i]-1
        s2 = frame.species[j]-1
        if self.dt[i,j] < bondcut[s1,s2]:
          if self.dt[i,j] > small:
            bond_tot[s1,s2] += self.dt[i,j]
            bondsq_tot[s1,s2] += self.dt[i,j]**2
            nbonds[s1,s2] += 1
            if self.dt[i,j] < bond_min[s1,s2]:
              bond_min[s1,s2] = self.dt[i,j]

            if printall:
              pair = "{}--{}".format(self.species[s1+1], self.species[s2+1])
              print(f'{pair}: {i:>4d}--{j:<4d} {self.dt[i,j]:>8.4f}')

    print("Mean bond lengths:")
    for i in range(self.nspec):
      for j in range(i,self.nspec):
        if nbonds[i,j] > 0:
          bond_avg[i,j] = bond_tot[i,j]/float(nbonds[i,j])
          bond_sd[i,j] = np.sqrt(bondsq_tot[i,j]/nbonds[i,j] - bond_avg[i,j]**2)
          pair = "{}-{}".format(self.species[i+1], self.species[j+1])
          print(f'{pair}: {bond_avg[i,j]:>8.4f} +/- {bond_sd[i,j]:>8.4f}')

    print("Minimum bond lengths:")
    for i in range(self.nspec):
      for j in range(i,self.nspec):
          pair = "{}-{}".format(self.species[i+1], self.species[j+1])
          print(f'{pair}: {bond_min[i,j]:>8.4f}')

class MSER:
  """Marginal Standard Error Rule heuristic 
  --- K P White, Simulation 69, 323 (1997)"""

  def __init__(self, nframes, varname, var_traj):
    self.propname = varname
    self.traj = np.asarray(var_traj)
    self.n_j = len(self.traj)
    if self.n_j < 2:
      raise ValueError('MSER requires at least two trajectory samples')
    self.mser = np.zeros(self.n_j, dtype='float')
    # stop before the end otherwise the MSER becomes very noisy
    self.mser_cut = min(200, max(1, self.n_j//2))
    self.n_candidates = self.n_j-self.mser_cut

  def get_point(self, d_j):
    sample = self.traj[d_j:]
    return np.sum((sample-np.mean(sample))**2)/len(sample)**2

  def get_mser(self):
    for i in range(self.n_j):
      self.mser[i] = self.get_point(i)

  def mser_min(self):
    return np.argmin(self.mser[:self.n_candidates])

  def plot_mser(self, steps):
    plt.figure("{} MSER".format(self.propname))
    plt.xlabel("step")
    plt.ylabel("MSER ({})".format(self.propname))
    plt.plot(steps[:self.n_candidates], self.mser[:self.n_candidates], 'k-')
    mser_min = self.mser_min()
    minimum_step = steps[mser_min]
    lab = "Minimum at step {}".format(minimum_step)
    plt.axvline(x=minimum_step, label=lab)
    plt.legend(loc="upper left")
    plt.savefig("mser.pdf", bbox_inches='tight')

  def dump_mser(self, steps):
    mser_fmt = "{0:>8d}{1:>16.6f}\n"
    filename = "mser.dat"
    with open(filename, 'w') as outfile:
      for i in range(self.n_j):
        outfile.write(mser_fmt.format(steps[i], self.mser[i]))

class VACF:
  """Velocity autocorrelation function"""

  def __init__(self, nat, dt, init_frame):
    self.nframes = 0
    self.nat = nat
    self.dt = dt
    self.init_v = init_frame.v
    self.vacf = []
    self.steps = []

  def update_vacf(self, step, frame):
    self.nframes += 1
    self.steps.append(step)
    self.vacf.append(0.0)
    for i in range(self.nat):
      self.vacf[-1] += np.dot(self.init_v[i,:], frame.v[i,:])

  def norm_vacf(self):
    self.vacf = np.array(self.vacf)/self.nat
    self.time = (np.array(self.steps, dtype='float') - self.steps[0])*self.dt

  def plot_vacf(self):
    filename = "vacf.pdf"
    plt.figure("VACF")
    plt.xlabel("t (fs)")
    plt.ylabel("C(t)")
    plt.xlim((self.time[0],self.time[-1]))
    plt.plot(self.time, self.vacf)
    plt.plot((0,self.time[-1]), (0, 0), 'k-')
    plt.savefig(filename, bbox_inches='tight')

  def dump_vacf(self):
    vacf_fmt = "{0:>12.4f}{1:>16.6f}\n"
    filename = "vacf.dat"
    with open(filename, 'w') as outfile:
      for i in range(self.nframes):
        outfile.write(vacf_fmt.format(self.time[i], self.vacf[i]))

class MSD:
  """Mean Squared Deviation"""

  def __init__(self, nat, dt, init_frame):
    self.nframes = 0
    self.nat = nat
    self.dt = dt
    self.init_r = init_frame.r
    self.r_prev = np.copy(self.init_r)
    self.msd = []
    self.steps = []
    self.init_cell = lattice_matrix(init_frame.lat)
    self.prev_cell = np.copy(self.init_cell)
    self.r_diff = np.zeros((self.nat,3), dtype='float')

  def update_msd(self, step, frame):
    self.steps.append(step)
    self.nframes += 1
    cell = lattice_matrix(frame.lat)
    self.msd.append(0.0)
    for i in range(self.nat):
      diff = disp_mic_npt(
        self.r_prev[i,:], frame.r[i,:],
        self.prev_cell, cell, self.init_cell)
      self.r_diff[i,:] += diff
      self.msd[-1] += np.sum(self.r_diff[i,:]**2)
    self.r_prev = np.copy(frame.r)
    self.prev_cell = np.copy(cell)

  def norm_msd(self):
    self.msd = np.array(self.msd)/self.nat
    self.time = (np.array(self.steps, dtype='float') - self.steps[0])*self.dt

  def plot_msd(self):
    filename = "msd.pdf"
    plt.figure("MSD")
    plt.xlabel("t (fs)")
    plt.ylabel("MSD")
    plt.xlim((self.time[0],self.time[-1]))
    plt.plot(self.time, self.msd)
    plt.plot((0,self.time[-1]), (0, 0), 'k-')
    plt.ylim(ymin=0)
    plt.savefig(filename, bbox_inches='tight')

  def dump_msd(self):
    msd_fmt = "{0:>12.4f}{1:>16.6f}\n"
    filename = "msd.dat"
    with open(filename, 'w') as outfile:
      for i in range(self.nframes):
        outfile.write(msd_fmt.format(self.time[i], self.msd[i]))
