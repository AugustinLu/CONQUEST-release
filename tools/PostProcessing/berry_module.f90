! -----------------------------------------------------------
! Module berry
! -----------------------------------------------------------
! Code area: PostProcessCQ
! -----------------------------------------------------------

!!****h* PostProcessCQ/berry
!!  NAME
!!   berry
!!  PURPOSE
!!   Macroscopic polarisation from the Berry phase on strings of k-points
!!   (King-Smith and Vanderbilt, PRB 47, 1651 (1993)), computed from the
!!   wavefunction coefficients written by CONQUEST (Process*WF.dat), and
!!   quantities built from several such calculations:
!!
!!    Process.Job pol : polarisation of one structure; writes a data file
!!    Process.Job dpo : polarisation change along a sequence of structures
!!                      and the mode effective charge of that distortion
!!    Process.Job bec : Born effective charge tensors by finite differences
!!                      of single-atom displacements
!!
!!   Bloch phase convention (as in DiagModule and pao_to_grid): the Bloch sum
!!   of PAO mu on atom I is sum_R exp(ik.(R+tau_I)) phi_mu(r-R-tau_I), so
!!   psi_k(r) is evaluated on the real-space grid directly from the
!!   coefficients.  The overlap between neighbouring k-points on a string is
!!
!!     M_mn(k_j,k_j+1) = <u_mk_j|u_nk_j+1>
!!                     = int_cell psi*_mk_j(r) psi_nk_j+1(r) exp(-i dk.r) dr
!!
!!   with dk = b_alpha/J along the reciprocal lattice vector b_alpha
!!   (b_alpha.a_beta = 2pi delta_alpha,beta).  The grid points are
!!   r = sum_i (n_i/N_i) a_i, so dk.r = 2pi n_alpha/(J N_alpha) for any cell.
!!   The last point, k_J = k_0 + b_alpha, uses psi(k_J) = psi(k_0) (periodic
!!   gauge), which is exact for the Bloch functions on the grid.  The Berry
!!   phase of a string is phi = -Im ln prod_j det M(k_j,k_j+1);
!!   x_alpha = phi/2pi is the sum of Wannier centres (one spin channel) in
!!   fractional coordinates along a_alpha, and with the reduced polarisation
!!
!!     pi_alpha = -f xbar_alpha + sum_I Z_I s_I,alpha  (units of e)
!!     P = (e / Omega) sum_alpha pi_alpha a_alpha,  f = 2 (no spin) or 1 per channel
!!
!!   (s_I fractional atomic coordinates), a Cartesian vector defined modulo
!!   the quanta e a_alpha/Omega.  Cells are general: lattice vectors a_i as
!!   the columns of lat_vec (non-orthogonal cells as in the general-cell
!!   CONQUEST); for an orthorhombic cell this reduces to P_alpha along x, y, z.
!!   Meshes reduced by time reversal are unfolded with psi_-k = conjg(psi_k)
!!   (collinear spin only).
!!  AUTHOR
!!   CONQUEST developers
!!  CREATION DATE
!!   2026/11/11
!!  MODIFICATION HISTORY
!!   2026/11/11 augustin
!!    General (non-orthogonal) cells: strings along b_alpha, lattice-vector
!!    grid, Cartesian polarisation and BECs, data file format 2 (lattice)
!!  SOURCE
!!
module berry

  use datatypes

  implicit none

  private
  public :: process_berry, process_pol_difference, process_bec

  ! Strings of one direction in one structure
  type berry_dir
     integer :: nstr = 0
     real(double), allocatable, dimension(:,:) :: kperp ! (2,nstr) fractional
     real(double), allocatable, dimension(:,:) :: x     ! (nstr,nspin) phase/2pi in [-1/2,1/2)
  end type berry_dir

  ! Everything needed from one structure to form polarisation differences
  type berry_run
     character(len=256) :: label
     real(double), dimension(3,3) :: lat              ! lattice vectors as columns (bohr)
     real(double), dimension(3,3) :: lat_inv          ! its inverse
     real(double) :: volume, spin_factor
     integer :: natoms, nspin
     integer, dimension(3) :: mesh
     integer, dimension(2) :: nocc = 0
     real(double), dimension(3) :: shift = 0.0_double
     logical :: have_nocc = .false., have_shift = .false. ! recorded in the data file
     integer, allocatable, dimension(:) :: species
     integer :: nsp = 0                               ! species labels recorded (0 = none)
     character(len=30), allocatable, dimension(:) :: splabel
     real(double), allocatable, dimension(:) :: zion
     real(double), allocatable, dimension(:,:) :: pos ! (3,natoms) bohr
     type(berry_dir), dimension(3) :: dir
  end type berry_run

  ! PAO values on the grid for one atom, independent of k (built once)
  type pao_table
     integer :: npts = 0, npao = 0
     integer, allocatable, dimension(:) :: idx        ! home grid point
     integer, allocatable, dimension(:,:) :: shift    ! (3,npts) image index s: home = actual - A s
     real(double), allocatable, dimension(:,:) :: val ! (npao,npts)
  end type pao_table
  type(pao_table), allocatable, dimension(:), save :: tables
  logical, save :: tables_built = .false.

  ! Overlap matrix between PAOs for the orthonormality check, one block per pair
  ! of atoms in range: atom a and atom b displaced from it by pr_d (including
  ! the lattice vector).  Element (nu,mu) of pair p is at
  ! pr_off(p) + nu + (mu-1)*bnp(a)
  integer, save :: nb = 0, n_pair = 0
  integer, allocatable, dimension(:), save :: boff, bnp   ! basis offset and PAO count per atom
  integer, allocatable, dimension(:), save :: pr_a, pr_b, pr_off
  real(double), allocatable, dimension(:,:), save :: pr_d
  real(double), allocatable, dimension(:), save :: Sblk

  integer, parameter :: berry_format = 2  ! 1: orthorhombic (Cell), 2: Lattice
  real(double), parameter :: kmatch_tol = 1.0e-3_double     ! fractional k tolerance
  real(double), parameter :: string_spread_warn = 0.25_double ! in units of 2pi
  real(double), parameter :: step_warn = 0.25_double          ! in units of 2pi

!!***

contains

  ! -----------------------------------------------------------
  ! Subroutine process_berry
  ! -----------------------------------------------------------

  !!****f* berry/process_berry *
  !!
  !!  NAME
  !!   process_berry
  !!  PURPOSE
  !!   Berry-phase polarisation of the structure in the current directory;
  !!   writes the string phases to Process.BerryFile for later differences
  !!  AUTHOR
  !!   CONQUEST developers
  !!  CREATION DATE
  !!   2026/11/11
  !!  SOURCE
  !!
  subroutine process_berry

    use numbers
    use local, only: nptsx, nptsy, nptsz, grid_x, grid_y, grid_z, &
         berry_mp, berry_mp_shift, berry_direction, berry_file, berry_table_mb, berry_max_mem_mb, evec_coeff
    use global_module, only: nspin, ni_in_cell, atom_coord, species_glob, lat_vec, cell_vol
    use species_module, only: charge, n_species, species_label
    use dimens, only: r_super_x, r_super_y, r_super_z
    use read, only: read_eigenvalues, read_psi_coeffs
    use angular_coeff_routines, only: set_prefac_real, set_fact, set_prefac
    use GenComms, only: cq_abort, cq_warn

    implicit none

    ! Local variables
    type(berry_run) :: run
    integer :: nfull, i_spin, alpha, p1, p2, i1, i2, j, J_a, i_str, nmax, ngrid, stat, i
    integer, dimension(3) :: npts, ijk
    integer, dimension(2) :: nocc
    integer, allocatable, dimension(:) :: kfile, string_pt
    logical, allocatable, dimension(:) :: kconj
    real(double), dimension(3) :: cell, dg
    real(double), allocatable, dimension(:,:) :: fmesh
    real(double) :: gpv, sum_arg, arg, logabs, min_logabs, x, mem_psi, mem_coef, mem_base, mem_tab
    complex(double_cplx), allocatable, dimension(:,:) :: psi_first, psi_cur, psi_nxt
    character(len=*), parameter :: sub_name = "process_berry"

    call check_serial
    ! A data file from an earlier run was removed when the input was read
    ! (clear_berry_outputs in read_module)
    cell = (/r_super_x, r_super_y, r_super_z/)
    npts = (/nptsx, nptsy, nptsz/)
    dg = (/grid_x, grid_y, grid_z/)
    gpv = cell_vol/real(nptsx*nptsy*nptsz,double)  ! grid-point volume (scales |det M| only)
    ngrid = nptsx*nptsy*nptsz
    ! cell holds |a_i| and dg the grid step length along a_i
    do i=1,3
       if(abs(real(npts(i),double)*dg(i)-cell(i))>1.0e-6_double*cell(i)) &
            call cq_abort("Berry phase: real-space grid does not span the cell along lattice vector ",i)
    end do
    ! PAO evaluation needs these tables
    call set_fact(8)
    call set_prefac(9)
    call set_prefac_real(9)
    call read_eigenvalues
    call read_psi_coeffs("Process", check=.true.)
    write(*,fmt='(/2x,"Berry-phase polarisation (King-Smith & Vanderbilt)")')
    write(*,fmt='(4x,"Lattice vector a",i1," (bohr): ",3f14.8)') (i, lat_vec(:,i), i=1,3)
    write(*,fmt='(4x,"Grid points:             ",3i8)') npts
    write(*,fmt='(4x,"Monkhorst-Pack mesh:     ",3i8)') berry_mp
    write(*,fmt='(4x,"Mesh shift (fractional): ",3f14.8)') berry_mp_shift
    ! Occupied bands, checks on insulating state and available coefficients
    call find_occupied_bands(nocc)
    nmax = maxval(nocc(1:nspin))
    ! Map the full mesh onto the k-points in the files (time reversal)
    call map_mesh(nfull, fmesh, kfile, kconj)
    ! Memory: four wavefunction-sized arrays (three here, one in overlap_phase)
    ! and the coefficients read from the files.  The PAO tables are built only
    ! if their actual size fits in what remains (build_pao_tables)
    mem_psi = four*real(nmax,double)*real(ngrid,double)*16.0_double/1.0e6_double
    mem_coef = real(size(evec_coeff),double)*16.0_double/1.0e6_double
    mem_base = mem_psi + mem_coef
    write(*,fmt='(4x,"Memory estimate: wavefunctions on grid ",f10.1," MB, coefficients ",f10.1, &
         &" MB")') mem_psi, mem_coef
    if(berry_max_mem_mb>zero .and. mem_base>berry_max_mem_mb) call cq_abort( &
         "Berry phase: estimated memory (MB) exceeds Process.BerryMaxMemoryMB ", mem_base, berry_max_mem_mb)
    ! Do the coefficients belong to these atomic positions?  Done before the
    ! work arrays above are allocated
    call check_orthonormality(mem_coef, nocc)
    ! PAO values on the grid, reused for every k-point if they fit within
    ! Process.BerryTableMB and what Process.BerryMaxMemoryMB leaves
    mem_tab = berry_table_mb
    if(berry_max_mem_mb>zero) mem_tab = min(mem_tab, berry_max_mem_mb - mem_base)
    call build_pao_tables(mem_tab)
    ! Set up the run record
    call init_run(run, lat_vec, berry_mp, nspin)
    run%label = '.'
    run%nocc = nocc
    run%shift = berry_mp_shift
    run%have_nocc = .true.
    run%have_shift = .true.
    allocate(psi_first(nmax,ngrid), psi_cur(nmax,ngrid), psi_nxt(nmax,ngrid), STAT=stat)
    if(stat/=0) call cq_abort("Berry phase: cannot allocate wavefunctions on grid ",nmax,ngrid)
    do alpha = 1, 3
       if(berry_direction/=0 .and. berry_direction/=alpha) cycle
       p1 = 1 + mod(alpha,3)
       p2 = 1 + mod(alpha+1,3)
       J_a = berry_mp(alpha)
       if(J_a==1) call cq_warn(sub_name, &
            "One k-point along the string (Resta limit): only valid for large cells; direction ",alpha)
       run%dir(alpha)%nstr = berry_mp(p1)*berry_mp(p2)
       allocate(run%dir(alpha)%kperp(2,run%dir(alpha)%nstr), &
            run%dir(alpha)%x(run%dir(alpha)%nstr,nspin))
       allocate(string_pt(J_a))
       write(*,fmt='(/4x,"Direction ",i1,": ",i5," strings of ",i4," k-points along b_",i1)') alpha, &
            run%dir(alpha)%nstr, J_a, alpha
       do i_spin = 1, nspin
          i_str = 0
          do i1 = 1, berry_mp(p1)
             do i2 = 1, berry_mp(p2)
                i_str = i_str + 1
                ! Mesh points along this string, in order of increasing k_alpha
                do j = 1, J_a
                   ijk(alpha) = j
                   ijk(p1) = i1
                   ijk(p2) = i2
                   string_pt(j) = mesh_index(ijk, berry_mp)
                end do
                run%dir(alpha)%kperp(1,i_str) = fmesh(p1,string_pt(1))
                run%dir(alpha)%kperp(2,i_str) = fmesh(p2,string_pt(1))
                call build_psi(kfile(string_pt(1)), kconj(string_pt(1)), i_spin, nocc(i_spin), &
                     nmax, ngrid, psi_first)
                psi_cur = psi_first
                sum_arg = zero
                min_logabs = BIG
                do j = 1, J_a
                   if(j<J_a) then
                      call build_psi(kfile(string_pt(j+1)), kconj(string_pt(j+1)), i_spin, &
                           nocc(i_spin), nmax, ngrid, psi_nxt)
                      call overlap_phase(psi_cur, psi_nxt, nocc(i_spin), nmax, ngrid, npts, alpha, &
                           J_a, gpv, arg, logabs)
                      psi_cur = psi_nxt
                   else ! Close the string: psi(k_0 + b) = psi(k_0)
                      call overlap_phase(psi_cur, psi_first, nocc(i_spin), nmax, ngrid, npts, alpha, &
                           J_a, gpv, arg, logabs)
                   end if
                   sum_arg = sum_arg + arg
                   min_logabs = min(min_logabs, logabs)
                end do
                x = -sum_arg/twopi
                x = x - floor(x + half)
                run%dir(alpha)%x(i_str,i_spin) = x
                ! Per-band geometric mean of |det M| (1 for a dense mesh)
                min_logabs = exp(min_logabs/real(nocc(i_spin),double))
                write(*,fmt='(6x,"Spin ",i1," string ",i5," k_perp ",2f9.5," phase/2pi ",f15.11, &
                     &" min|det M|^(1/N) ",f8.5)') i_spin, i_str, run%dir(alpha)%kperp(:,i_str), x, &
                     min_logabs
                if(min_logabs < 0.7_double) call cq_warn(sub_name, &
                     "Small overlap |det M|^(1/N) on a string: mesh too coarse or not insulating ", &
                     min_logabs)
             end do
          end do
       end do
       deallocate(string_pt)
    end do
    deallocate(psi_first, psi_cur, psi_nxt)
    ! Atoms
    run%natoms = ni_in_cell
    allocate(run%species(ni_in_cell), run%zion(ni_in_cell), run%pos(3,ni_in_cell))
    do i = 1, ni_in_cell
       run%species(i) = species_glob(i)
       run%zion(i) = charge(species_glob(i))
       run%pos(:,i) = atom_coord(:,i)
    end do
    run%nsp = n_species
    allocate(run%splabel(n_species))
    run%splabel = species_label(1:n_species)
    call report_polarisation(run)
    call write_berry_file(run, trim(berry_file))
    write(*,fmt='(/4x,"Berry-phase data written to ",a)') trim(berry_file)
    return
  end subroutine process_berry
  !!***

  ! -----------------------------------------------------------
  ! Subroutine find_occupied_bands
  ! -----------------------------------------------------------
  !
  ! Number of occupied bands per spin; checks that the system is an insulator
  ! with the same occupation at every k-point (from the Fermi level, and from
  ! the occupations in eigenvalues.dat), and that the coefficients of all
  ! occupied bands were written out by CONQUEST.
  !
  subroutine find_occupied_bands(nocc)

    use numbers
    use local, only: nkp, efermi, eigenvalues, occupations, n_bands_total, band_active_kp, &
         band_full_to_active, berry_nocc_in, berry_net_charge, occ_missing
    use global_module, only: nspin, ni_in_cell, species_glob
    use species_module, only: charge
    use units, only: HaToeV
    use GenComms, only: cq_abort, cq_warn

    implicit none

    integer, dimension(2), intent(out) :: nocc

    ! Largest occupation error accepted; smaller ones visible in the four
    ! decimals of eigenvalues.dat give a warning
    real(double), parameter :: occ_tol = 0.01_double, occ_warn = 5.0e-5_double
    integer :: i_spin, i_kp, i_band, n, n_lo, n_hi, n_first, kp_change, n_change
    integer, dimension(2) :: where_worst
    character(len=80) :: loc
    real(double) :: n_elec, homo, lumo, target_occ, dev, worst
    character(len=*), parameter :: sub_name = "find_occupied_bands"

    nocc = 0
    n_elec = berry_net_charge
    do n = 1, ni_in_cell
       n_elec = n_elec + charge(species_glob(n))
    end do
    if(abs(berry_net_charge)>RD_ERR) call cq_warn(sub_name, &
         "Net charge in cell: the polarisation of a charged cell depends on the origin ", &
         berry_net_charge)
    do i_spin = 1, nspin
       ! Count bands below the Fermi level at each k-point
       n_lo = huge(1)
       n_hi = -1
       kp_change = 0
       n_change = 0
       do i_kp = 1, nkp
          n = count(eigenvalues(1:n_bands_total,i_kp,i_spin) < efermi(i_spin))
          if(i_kp==1) n_first = n
          if(n/=n_first .and. kp_change==0) then
             kp_change = i_kp
             n_change = n
          end if
          n_lo = min(n_lo, n)
          n_hi = max(n_hi, n)
       end do
       if(berry_nocc_in(i_spin)>0) then
          ! Count given in the input: used as is; the electron count and gap
          ! checks below still apply
          if(berry_nocc_in(i_spin)>n_bands_total) call cq_abort( &
               "Berry phase: Process.BerryNumOccupied exceeds the number of bands ", &
               berry_nocc_in(i_spin), n_bands_total)
          if(n_lo/=n_hi) then
             call cq_warn(sub_name, "Number of bands below Ef changes with k (lowest, highest); "// &
                  "using Process.BerryNumOccupied ", n_lo, n_hi)
          else if(berry_nocc_in(i_spin)/=n_lo) then
             call cq_warn(sub_name, "Number of occupied bands from input differs from count below Ef: ", &
                  berry_nocc_in(i_spin), n_lo)
          end if
          nocc(i_spin) = berry_nocc_in(i_spin)
       else
          if(n_lo/=n_hi) call cq_abort("Berry phase: number of bands below Ef changes with k (metal?; "// &
               "set Process.BerryNumOccupied for an insulator) at k-point ", kp_change, n_change)
          nocc(i_spin) = n_lo
       end if
       if(nocc(i_spin)<1) call cq_abort("Berry phase: no occupied bands for spin ",i_spin)
       homo = maxval(eigenvalues(nocc(i_spin),1:nkp,i_spin))
       if(nocc(i_spin)<n_bands_total) then
          lumo = minval(eigenvalues(nocc(i_spin)+1,1:nkp,i_spin))
          write(*,fmt='(4x,"Spin ",i1,": ",i6," occupied bands; HOMO ",f12.6," LUMO ",f12.6, &
               &" Ha; gap ",f10.4," eV")') i_spin, nocc(i_spin), homo, lumo, (lumo-homo)*HaToeV
          if(lumo-homo < 1.0e-3_double) call cq_warn(sub_name, &
               "Band gap (eV) is (nearly) closed; the Berry phase needs an insulator ", &
               (lumo-homo)*HaToeV)
       else
          write(*,fmt='(4x,"Spin ",i1,": ",i6," occupied bands; HOMO ",f12.6," Ha")') &
               i_spin, nocc(i_spin), homo
       end if
       ! Occupations of the SCF (smearing): the Berry phase takes the first nocc
       ! bands as full and the others as empty
       worst = zero
       where_worst = 0
       do i_kp = 1, nkp
          do i_band = 1, n_bands_total
             target_occ = zero
             if(i_band<=nocc(i_spin)) target_occ = one
             dev = abs(occupations(i_band,i_kp,i_spin) - target_occ)
             if(occupations(i_band,i_kp,i_spin)/=occ_missing .and. dev>worst) then
                worst = dev
                where_worst = (/i_kp, i_band/)
             end if
          end do
       end do
       if(any(occupations(:,:,i_spin)==occ_missing)) call cq_warn(sub_name, &
            "No occupations in eigenvalues.dat for some bands: fractional occupation not checked there. Spin ", i_spin)
       if(worst>occ_warn) then
          write(loc,'("spin ",i1,", k-point ",i6,", band ",i6)') i_spin, where_worst
          ! (small margin: the occupations have four decimals)
          if(worst>occ_tol+1.0e-6_double .and. berry_nocc_in(i_spin)==0) call cq_abort("Berry phase: "// &
               "fractional occupations in eigenvalues.dat ("//trim(loc)//"): the bands taken as occupied are "// &
               "not those of the SCF (smearing too large for the gap, or a metal). Process.BerryNumOccupied "// &
               "(and Process.BerryNumOccupiedDown) override this. Difference from 0 or 1, limit ", worst, occ_tol)
          call cq_warn(sub_name, "Fractional occupations in eigenvalues.dat ("//trim(loc)//"): the SCF density is "// &
               "not that of the occupied bands used here; check the smearing and the gap. Difference ", worst)
       end if
       ! Coefficients present?
       do i_band = 1, nocc(i_spin)
          if(band_full_to_active(i_band)==0) call cq_abort( &
               "Berry phase: an occupied band is not in Process*WF.dat; set IO.maxnoWF and "// &
               "WaveFunctionsOut to bands 1..N_occ. Band ", i_band)
          do i_kp = 1, nkp
             if(band_active_kp(i_band,i_kp,i_spin)/=1) call cq_abort( &
                  "Berry phase: occupied band missing from Process*WF.dat at k-point ", i_kp, i_band)
          end do
       end do
    end do
    if(nspin==1) then
       if(abs(two*real(nocc(1),double)-n_elec)>1.0e-6_double) call cq_abort( &
            "Berry phase: 2 x occupied bands differs from the number of electrons ", &
            two*real(nocc(1),double), n_elec)
    else
       if(abs(real(nocc(1)+nocc(2),double)-n_elec)>1.0e-6_double) call cq_abort( &
            "Berry phase: occupied bands (up+down) differ from the number of electrons ", &
            real(nocc(1)+nocc(2),double), n_elec)
    end if
    return
  end subroutine find_occupied_bands

  ! -----------------------------------------------------------
  ! Function mesh_index
  ! -----------------------------------------------------------
  integer function mesh_index(ijk, mp)

    implicit none

    integer, dimension(3), intent(in) :: ijk, mp

    mesh_index = ijk(3) + (ijk(2)-1)*mp(3) + (ijk(1)-1)*mp(2)*mp(3)
  end function mesh_index

  ! -----------------------------------------------------------
  ! Subroutine map_mesh
  ! -----------------------------------------------------------
  !
  ! Rebuilds the full Monkhorst-Pack mesh exactly as CONQUEST does
  ! (initial_read_module), and finds for each mesh point the k-point in
  ! eigenvalues.dat equal to it or to minus it (meshes reduced by time
  ! reversal), modulo a reciprocal lattice vector.  The Cartesian k-points
  ! read from eigenvalues.dat (5 decimals) are converted to fractional
  ! reciprocal coordinates q = A^T k/2pi, snapped to exact mesh values, and
  ! converted back, k = 2pi A^-T q.
  !
  subroutine map_mesh(nfull, fmesh, kfile, kconj)

    use numbers
    use local, only: nkp, kx, ky, kz, berry_mp, berry_mp_shift
    use global_module, only: lat_vec, lat_vec_inv
    use GenComms, only: cq_abort

    implicit none

    integer, intent(out) :: nfull
    real(double), allocatable, dimension(:,:), intent(out) :: fmesh
    integer, allocatable, dimension(:), intent(out) :: kfile
    logical, allocatable, dimension(:), intent(out) :: kconj

    integer :: i, j, k, n, i_kp, n_conj
    integer, dimension(3) :: ijk
    real(double), dimension(3) :: d
    real(double), allocatable, dimension(:,:) :: kfrac
    real(double) :: tol
    logical :: found

    ! Matching tolerance: well below the mesh spacing for any mesh
    tol = min(kmatch_tol, 0.1_double/real(maxval(berry_mp),double))
    nfull = product(berry_mp)
    allocate(fmesh(3,nfull), kfile(nfull), kconj(nfull))
    do i = 1, berry_mp(1)
       do j = 1, berry_mp(2)
          do k = 1, berry_mp(3)
             ijk = (/i,j,k/)
             n = mesh_index(ijk, berry_mp)
             fmesh(:,n) = real(2*ijk - berry_mp - 1,double)/real(2*berry_mp,double) + berry_mp_shift
          end do
       end do
    end do
    ! Fractional k-points from the file, snapped to the mesh
    allocate(kfrac(3,nkp))
    do i_kp = 1, nkp
       d = (/kx(i_kp), ky(i_kp), kz(i_kp)/)
       kfrac(:,i_kp) = matmul(transpose(lat_vec), d)/twopi
       found = .false.
       do n = 1, nfull
          d = kfrac(:,i_kp) - fmesh(:,n)
          if(all(abs(d-anint(d))<tol)) then
             kfrac(:,i_kp) = fmesh(:,n) + anint(d)
             found = .true.
             exit
          end if
       end do
       if(.not.found) call cq_abort("Berry phase: k-point in eigenvalues.dat is not on the MP mesh "// &
            "given by the Diag.MP* keywords: ", i_kp)
       d = twopi*matmul(transpose(lat_vec_inv), kfrac(:,i_kp))
       kx(i_kp) = d(1)
       ky(i_kp) = d(2)
       kz(i_kp) = d(3)
    end do
    ! Each mesh point: a file k-point equal to it, or to minus it
    n_conj = 0
    do n = 1, nfull
       kfile(n) = 0
       kconj(n) = .false.
       do i_kp = 1, nkp
          d = kfrac(:,i_kp) - fmesh(:,n)
          if(all(abs(d-anint(d))<tol)) then
             kfile(n) = i_kp
             exit
          end if
       end do
       if(kfile(n)==0) then
          do i_kp = 1, nkp
             d = -kfrac(:,i_kp) - fmesh(:,n)
             if(all(abs(d-anint(d))<tol)) then
                kfile(n) = i_kp
                kconj(n) = .true.
                n_conj = n_conj + 1
                exit
             end if
          end do
       end if
       if(kfile(n)==0) call cq_abort("Berry phase: mesh point not found in eigenvalues.dat "// &
            "(neither k nor -k): ", n)
    end do
    write(*,fmt='(4x,"Full mesh: ",i6," k-points; ",i6," in files, ",i6," from time reversal")') &
         nfull, nkp, n_conj
    deallocate(kfrac)
    return
  end subroutine map_mesh

  ! -----------------------------------------------------------
  ! Subroutine build_psi
  ! -----------------------------------------------------------
  !
  ! Occupied Bloch functions at file k-point i_kp on the real-space grid,
  ! psi(band, grid point), with grid point (ix,iy,iz) at
  ! ((ix-1)/N_1) a_1 + ((iy-1)/N_2) a_2 + ((iz-1)/N_3) a_3.
  ! Normalised so that sum_r |psi|^2 dV = 1 over the cell.  With conj the
  ! complex conjugate (the Bloch function at -k) is returned.
  !
  subroutine build_psi(i_kp, conj, i_spin, nocc, nmax, ngrid, psi)

    use numbers
    use local, only: nptsx, nptsy, nptsz, evec_coeff, kx, ky, kz, &
         band_full_to_active
    use global_module, only: ni_in_cell, atom_coord, species_glob, lat_vec
    use pao_format, only: pao
    use dimens, only: RadiusAtomf
    use species_module, only: nsf_species
    use angular_coeff_routines, only: evaluate_pao
    use GenComms, only: cq_abort

    implicit none

    integer, intent(in) :: i_kp, i_spin, nocc, nmax, ngrid
    logical, intent(in) :: conj
    complex(double_cplx), dimension(nmax,ngrid), intent(out) :: psi

    integer :: i_atom, i_spec, i_l, i_zeta, i_m, npao, np, i_band, ib
    integer :: ix, iy, iz, jx, jy, jz, sx, sy, sz, idx
    integer, dimension(3) :: lo, hi
    real(double) :: dx, dy, dz, rc2, phase_atom, ph
    real(double), dimension(3) :: kvec, kA, rz, ryz, r
    real(double), dimension(3,3) :: g
    real(double), allocatable, dimension(:) :: vals
    real(double), allocatable, dimension(:,:) :: cr, ci, wr, wi
    complex(double_cplx), allocatable, dimension(:,:) :: coefT
    complex(double_cplx) :: phase
    integer :: p0, nc
    integer, parameter :: chunk = 2048

    psi = cmplx(zero,zero,double_cplx)
    call grid_steps(g)
    kvec = (/kx(i_kp), ky(i_kp), kz(i_kp)/)
    ! k.a_j: the phase of the lattice translation A s is k.(A s) = sum_j kA(j) s_j
    do ix = 1, 3
       kA(ix) = dot_product(kvec, lat_vec(:,ix))
    end do
    allocate(vals(size(evec_coeff,1)), coefT(nocc,size(evec_coeff,1)))
    if(tables_built) then
       ! Fast path: PAO values stored; only phases and coefficients change with k.
       ! W = C^T val for a chunk of points (two dgemm for real and imaginary
       ! parts of C), then psi(:,idx) += phase * W(:,p)
       allocate(cr(nocc,size(evec_coeff,1)), ci(nocc,size(evec_coeff,1)), &
            wr(nocc,chunk), wi(nocc,chunk))
       do i_atom = 1, ni_in_cell
          npao = tables(i_atom)%npao
          do ib = 1, nocc
             i_band = band_full_to_active(ib)
             cr(ib,1:npao) = real(evec_coeff(1:npao, i_atom, i_band, i_kp, i_spin),double)
             ci(ib,1:npao) = aimag(evec_coeff(1:npao, i_atom, i_band, i_kp, i_spin))
          end do
          phase_atom = dot_product(kvec, atom_coord(:,i_atom))
          do p0 = 1, tables(i_atom)%npts, chunk
             nc = min(chunk, tables(i_atom)%npts - p0 + 1)
             call dgemm('N','N', nocc, nc, npao, one, cr, nocc, tables(i_atom)%val(1,p0), &
                  npao, zero, wr, nocc)
             call dgemm('N','N', nocc, nc, npao, one, ci, nocc, tables(i_atom)%val(1,p0), &
                  npao, zero, wi, nocc)
             do np = p0, p0 + nc - 1
                ph = phase_atom - kA(1)*real(tables(i_atom)%shift(1,np),double) &
                     - kA(2)*real(tables(i_atom)%shift(2,np),double) &
                     - kA(3)*real(tables(i_atom)%shift(3,np),double)
                phase = cmplx(cos(ph),sin(ph),double_cplx)
                idx = tables(i_atom)%idx(np)
                psi(1:nocc,idx) = psi(1:nocc,idx) + &
                     phase*cmplx(wr(1:nocc,np-p0+1), wi(1:nocc,np-p0+1), double_cplx)
             end do
          end do
       end do
       if(conj) psi(1:nocc,:) = conjg(psi(1:nocc,:))
       deallocate(vals, coefT, cr, ci, wr, wi)
       return
    end if
    do i_atom = 1, ni_in_cell
       i_spec = species_glob(i_atom)
       ! Number of PAOs on this atom
       npao = 0
       do i_l = 0, pao(i_spec)%greatest_angmom
          npao = npao + (2*i_l+1)*pao(i_spec)%angmom(i_l)%n_zeta_in_angmom
       end do
       if(npao>size(evec_coeff,1) .or. npao/=nsf_species(i_spec)) &
            call cq_abort("Berry phase: PAO count differs from the coefficients read "// &
            "(ion files do not match the run) on atom ", i_atom, npao)
       do ib = 1, nocc
          i_band = band_full_to_active(ib)
          coefT(ib,1:npao) = evec_coeff(1:npao, i_atom, i_band, i_kp, i_spin)
       end do
       phase_atom = dot_product(kvec, atom_coord(:,i_atom))
       rc2 = RadiusAtomf(i_spec)**2
       call atom_grid_bounds(atom_coord(:,i_atom), RadiusAtomf(i_spec), lo, hi)
       do iz = lo(3), hi(3)
          rz = g(:,3)*real(iz,double)
          jz = modulo(iz,nptsz) + 1
          sz = (iz - modulo(iz,nptsz))/nptsz   ! image index: home point = actual - A s
          do iy = lo(2), hi(2)
             ryz = rz + g(:,2)*real(iy,double)
             jy = modulo(iy,nptsy) + 1
             sy = (iy - modulo(iy,nptsy))/nptsy
             do ix = lo(1), hi(1)
                r = ryz + g(:,1)*real(ix,double)
                dx = r(1) - atom_coord(1,i_atom)
                dy = r(2) - atom_coord(2,i_atom)
                dz = r(3) - atom_coord(3,i_atom)
                if(dx*dx+dy*dy+dz*dz > rc2) cycle
                jx = modulo(ix,nptsx) + 1
                sx = (ix - modulo(ix,nptsx))/nptsx
                ! Contribution of the image atom at tau - A s to the home grid point
                ph = phase_atom - kA(1)*real(sx,double) - kA(2)*real(sy,double) &
                     - kA(3)*real(sz,double)
                phase = cmplx(cos(ph),sin(ph),double_cplx)
                np = 0
                do i_l = 0, pao(i_spec)%greatest_angmom
                   do i_zeta = 1, pao(i_spec)%angmom(i_l)%n_zeta_in_angmom
                      do i_m = -i_l, i_l
                         np = np + 1
                         call evaluate_pao(i_spec,i_l,i_zeta,i_m,dx,dy,dz,vals(np))
                      end do
                   end do
                end do
                idx = jx + (jy-1)*nptsx + (jz-1)*nptsx*nptsy
                psi(1:nocc,idx) = psi(1:nocc,idx) + phase*matmul(coefT(1:nocc,1:npao), vals(1:npao))
             end do
          end do
       end do
    end do
    if(conj) psi(1:nocc,:) = conjg(psi(1:nocc,:))
    deallocate(vals, coefT)
    return
  end subroutine build_psi

  ! -----------------------------------------------------------
  ! Subroutine build_pao_tables
  ! -----------------------------------------------------------
  !
  ! Stores the PAO values of every atom on the grid points within its
  ! radius, with the home grid point and lattice image of each point, if
  ! the tables fit into max_mb megabytes.  build_psi then only applies the
  ! Bloch phases and coefficients for each k-point.
  !
  subroutine build_pao_tables(max_mb)

    use numbers
    use local, only: nptsx, nptsy, nptsz, evec_coeff
    use global_module, only: ni_in_cell, atom_coord, species_glob
    use pao_format, only: pao
    use dimens, only: RadiusAtomf
    use species_module, only: nsf_species
    use angular_coeff_routines, only: evaluate_pao
    use GenComms, only: cq_abort

    implicit none

    real(double), intent(in) :: max_mb

    integer :: i_atom, i_spec, i_l, i_zeta, i_m, npao, np, n, pass, stat
    integer :: ix, iy, iz
    integer, dimension(3) :: lo, hi
    real(double) :: dx, dy, dz, rc2, mbytes
    real(double), dimension(3) :: rz, ryz, r
    real(double), dimension(3,3) :: g

    call grid_steps(g)
    allocate(tables(ni_in_cell))
    mbytes = zero
    do pass = 1, 2 ! 1: count points, 2: fill
       do i_atom = 1, ni_in_cell
          i_spec = species_glob(i_atom)
          npao = 0
          do i_l = 0, pao(i_spec)%greatest_angmom
             npao = npao + (2*i_l+1)*pao(i_spec)%angmom(i_l)%n_zeta_in_angmom
          end do
          if(npao>size(evec_coeff,1) .or. npao/=nsf_species(i_spec)) &
            call cq_abort("Berry phase: PAO count differs from the coefficients read "// &
               "(ion files do not match the run) on atom ", i_atom, npao)
          if(pass==2) then
             n = tables(i_atom)%npts
             allocate(tables(i_atom)%idx(n), tables(i_atom)%shift(3,n), tables(i_atom)%val(npao,n), &
                  STAT=stat)
             if(stat/=0) call cq_abort("Berry phase: cannot allocate PAO table for atom ", i_atom)
          end if
          tables(i_atom)%npao = npao
          rc2 = RadiusAtomf(i_spec)**2
          call atom_grid_bounds(atom_coord(:,i_atom), RadiusAtomf(i_spec), lo, hi)
          n = 0
          do iz = lo(3), hi(3)
             rz = g(:,3)*real(iz,double)
             do iy = lo(2), hi(2)
                ryz = rz + g(:,2)*real(iy,double)
                do ix = lo(1), hi(1)
                   r = ryz + g(:,1)*real(ix,double)
                   dx = r(1) - atom_coord(1,i_atom)
                   dy = r(2) - atom_coord(2,i_atom)
                   dz = r(3) - atom_coord(3,i_atom)
                   if(dx*dx+dy*dy+dz*dz > rc2) cycle
                   n = n + 1
                   if(pass==2) then
                      tables(i_atom)%idx(n) = modulo(ix,nptsx) + 1 + modulo(iy,nptsy)*nptsx + &
                           modulo(iz,nptsz)*nptsx*nptsy
                      tables(i_atom)%shift(1,n) = (ix - modulo(ix,nptsx))/nptsx
                      tables(i_atom)%shift(2,n) = (iy - modulo(iy,nptsy))/nptsy
                      tables(i_atom)%shift(3,n) = (iz - modulo(iz,nptsz))/nptsz
                      np = 0
                      do i_l = 0, pao(i_spec)%greatest_angmom
                         do i_zeta = 1, pao(i_spec)%angmom(i_l)%n_zeta_in_angmom
                            do i_m = -i_l, i_l
                               np = np + 1
                               call evaluate_pao(i_spec,i_l,i_zeta,i_m,dx,dy,dz,tables(i_atom)%val(np,n))
                            end do
                         end do
                      end do
                   end if
                end do
             end do
          end do
          if(pass==1) then
             tables(i_atom)%npts = n
             mbytes = mbytes + real(n,double)*(16.0_double + 8.0_double*real(npao,double))/1.0e6_double
          end if
       end do
       if(pass==1) then
          if(mbytes>max_mb) then
             write(*,fmt='(4x,"PAO tables would need ",f10.1," MB > ",f10.1," MB (Process.BerryTableMB, ", &
                  &"or what Process.BerryMaxMemoryMB leaves); evaluating PAOs for each k-point")') mbytes, max_mb
             deallocate(tables)
             return
          end if
          write(*,fmt='(4x,"PAO tables on grid: ",f10.1," MB")') mbytes
       end if
    end do
    tables_built = .true.
    return
  end subroutine build_pao_tables

  ! -----------------------------------------------------------
  ! Subroutine grid_steps
  ! -----------------------------------------------------------
  !
  ! Cartesian grid step vectors g_i = a_i/N_i (columns): grid point with
  ! integer indices n is at sum_i n_i g_i (the general-cell CONQUEST grid)
  !
  subroutine grid_steps(g)

    use local, only: nptsx, nptsy, nptsz
    use global_module, only: lat_vec

    implicit none

    real(double), dimension(3,3), intent(out) :: g

    g(:,1) = lat_vec(:,1)/real(nptsx,double)
    g(:,2) = lat_vec(:,2)/real(nptsy,double)
    g(:,3) = lat_vec(:,3)/real(nptsz,double)
    return
  end subroutine grid_steps

  ! -----------------------------------------------------------
  ! Subroutine atom_grid_bounds
  ! -----------------------------------------------------------
  !
  ! Range of (unwrapped) grid indices along each lattice vector containing
  ! every grid point within rc of the atom at tau.  A point r with
  ! |r - tau| <= rc has fractional coordinate i within rc |row_i(A^-1)| of
  ! that of tau; one extra point on each side guards against rounding.
  !
  subroutine atom_grid_bounds(tau, rc, lo, hi)

    use local, only: nptsx, nptsy, nptsz
    use global_module, only: lat_vec_inv

    implicit none

    real(double), dimension(3), intent(in) :: tau
    real(double), intent(in) :: rc
    integer, dimension(3), intent(out) :: lo, hi

    integer :: i
    integer, dimension(3) :: npts
    real(double) :: f, h

    npts = (/nptsx, nptsy, nptsz/)
    do i = 1, 3
       f = dot_product(lat_vec_inv(i,:), tau)
       h = rc*sqrt(dot_product(lat_vec_inv(i,:), lat_vec_inv(i,:)))
       lo(i) = floor((f - h)*real(npts(i),double)) - 1
       hi(i) = floor((f + h)*real(npts(i),double)) + 1
    end do
    return
  end subroutine atom_grid_bounds

  ! -----------------------------------------------------------
  ! Subroutine overlap_phase
  ! -----------------------------------------------------------
  !
  ! M_mn = sum_r conjg(psiA_m(r)) psiB_n(r) exp(-i dk.r) dV, dk = b_alpha/J;
  ! with r = sum_i (n_i/N_i) a_i, dk.r = 2pi n_alpha/(J N_alpha) in any cell.
  ! Returns arg det M and ln|det M| from the LU decomposition (no overflow).
  !
  subroutine overlap_phase(psiA, psiB, n, nmax, ngrid, npts, alpha, J, gpv, arg, logabs)

    use numbers
    use GenComms, only: cq_abort

    implicit none

    integer, intent(in) :: n, nmax, ngrid, alpha, J
    integer, dimension(3), intent(in) :: npts
    complex(double_cplx), dimension(nmax,ngrid), intent(in) :: psiA, psiB
    real(double), intent(in) :: gpv
    real(double), intent(out) :: arg, logabs

    integer :: ix, iy, iz, idx, ia, i, info
    integer, dimension(3) :: ijk
    integer, allocatable, dimension(:) :: ipiv
    real(double) :: t
    complex(double_cplx), allocatable, dimension(:) :: ph
    complex(double_cplx), allocatable, dimension(:,:) :: Bp, MT

    allocate(ph(npts(alpha)), Bp(n,ngrid), MT(n,n), ipiv(n))
    do ia = 1, npts(alpha)
       t = -twopi*real(ia-1,double)/(real(J,double)*real(npts(alpha),double))
       ph(ia) = cmplx(cos(t),sin(t),double_cplx)
    end do
    do iz = 1, npts(3)
       ijk(3) = iz
       do iy = 1, npts(2)
          ijk(2) = iy
          do ix = 1, npts(1)
             ijk(1) = ix
             idx = ix + (iy-1)*npts(1) + (iz-1)*npts(1)*npts(2)
             Bp(1:n,idx) = psiB(1:n,idx)*ph(ijk(alpha))
          end do
       end do
    end do
    ! MT(i,j) = sum_r Bp(i,r) conjg(psiA(j,r)) = M(j,i)
    call zgemm('N','C', n, n, ngrid, cmplx(gpv,zero,double_cplx), Bp, n, psiA, nmax, &
         cmplx(zero,zero,double_cplx), MT, n)
    call zgetrf(n, n, MT, n, ipiv, info)
    if(info/=0) call cq_abort("Berry phase: singular overlap matrix between neighbouring k-points ",info)
    arg = zero
    logabs = zero
    do i = 1, n
       arg = arg + atan2(aimag(MT(i,i)), real(MT(i,i),double))
       logabs = logabs + log(abs(MT(i,i)))
       if(ipiv(i)/=i) arg = arg + pi
    end do
    if(.not.(abs(arg)<=huge(arg) .and. abs(logabs)<=huge(logabs))) call cq_abort( &
         "Berry phase: overlap determinant between neighbouring k-points is not a finite number")
    deallocate(ph, Bp, MT, ipiv)
    return
  end subroutine overlap_phase

  ! -----------------------------------------------------------
  ! Subroutine check_memory
  ! -----------------------------------------------------------
  !
  ! Aborts if the estimated memory in use (MB) exceeds Process.BerryMaxMemoryMB
  !
  subroutine check_memory(mb, what)

    use numbers
    use local, only: berry_max_mem_mb
    use GenComms, only: cq_abort

    implicit none

    real(double), intent(in) :: mb
    character(len=*), intent(in) :: what

    if(berry_max_mem_mb>zero .and. mb>berry_max_mem_mb) call cq_abort("Berry phase: estimated memory "// &
         "(MB) with the "//what//" exceeds Process.BerryMaxMemoryMB ", mb, berry_max_mem_mb)
    return
  end subroutine check_memory

  ! -----------------------------------------------------------
  ! Subroutine build_overlap_pairs
  ! -----------------------------------------------------------
  !
  ! Overlap matrix S between the PAOs of every pair of atoms in range (atom a
  ! at tau_a, atom b in the cell L at tau_b + A L, any lattice A), as two-centre
  ! integrals without the grid (the overlap part of the release branch's
  ! build_pair_matrices_analytic).  With f(r) = A(r) Y_lm(r^) (A including r^l,
  ! real harmonics) the Fourier transform is 4 pi (-i)^l At(k) Y_lm(k^),
  ! At(k) = int r^2 A(r) j_l(kr) dr, and
  !   <f_a|f_b(. - d)> = 8 sum_LM i^(la-lb-L) G(la ma, lb mb, L M) Y_LM(d^)
  !                      int k^2 At_a(k) Bt_b(k) j_L(kd) dk,
  ! G = int Y Y Y dOmega, integrated with CONQUEST's real harmonics
  ! (re_sph_hrmnc) on an exact product quadrature; the radial integrals are
  ! tabulated against d.  Only the separations d depend on the lattice.
  !
  subroutine build_overlap_pairs(mem_base)

    use numbers
    use global_module, only: ni_in_cell, atom_coord, species_glob, lat_vec, lat_vec_inv
    use species_module, only: n_species, nsf_species
    use pao_format, only: pao
    use angular_coeff_routines, only: re_sph_hrmnc, convert_basis
    use GenComms, only: cq_abort

    implicit none

    real(double), intent(in) :: mem_base   ! memory in use already (MB)

    integer, parameter :: nrad = 2001, nth = 16, nph = 32, lang = 6  ! exact up to l = 3
    real(double), parameter :: kmax = 40.0_double, dd = 0.02_double
    integer :: sp, l, nz, i, j, k, nt, nd, ta, tb, LL, MM, p, a, b, i1, i2, i3, pass
    integer :: la, ma, lb, mb, nza, nzb, lmax_pao, ncol, nzmax, id, nua, mub, lt, stat, nk
    integer, allocatable, dimension(:,:,:) :: tS       ! (sp,l,nz) -> transform index
    real(double), allocatable, dimension(:,:) :: ft, jl, wcol
    real(double), allocatable, dimension(:,:,:) :: tabI
    real(double), allocatable, dimension(:) :: kk, wk, rr, wr, Ar, xq, wq, rmax_sp
    real(double), allocatable, dimension(:,:) :: ylm   ! (lm, quadrature point)
    real(double), allocatable, dimension(:,:,:) :: gnt ! (lm_a, lm_b, LM)
    real(double), dimension(3) :: d, f, fmin, fmax
    real(double) :: dk, dr, rc, del_r, dist, theta, phi, val, w, ylmd(0:lang*lang+2*lang)
    real(double) :: mb_tab, mb_work, mb_s, r_el, reach
    integer, dimension(3) :: nmax

    ! Basis: offset and number of PAOs of every atom
    allocate(boff(ni_in_cell), bnp(ni_in_cell))
    nb = 0
    do a = 1, ni_in_cell
       boff(a) = nb
       bnp(a) = 0
       do l = 0, pao(species_glob(a))%greatest_angmom
          bnp(a) = bnp(a) + (2*l+1)*pao(species_glob(a))%angmom(l)%n_zeta_in_angmom
       end do
       if(bnp(a)/=nsf_species(species_glob(a))) call cq_abort("Berry phase: PAO count differs from the "// &
            "coefficients read (ion files do not match the run) on atom ", a, bnp(a))
       nb = nb + bnp(a)
    end do
    lmax_pao = 0
    nzmax = 0
    allocate(rmax_sp(n_species))
    rmax_sp = zero
    do sp = 1, n_species
       lmax_pao = max(lmax_pao, pao(sp)%greatest_angmom)
       do l = 0, pao(sp)%greatest_angmom
          nzmax = max(nzmax, pao(sp)%angmom(l)%n_zeta_in_angmom)
          do nz = 1, pao(sp)%angmom(l)%n_zeta_in_angmom
             rmax_sp(sp) = max(rmax_sp(sp), pao(sp)%angmom(l)%zeta(nz)%cutoff)
          end do
       end do
    end do
    if(2*lmax_pao>lang) call cq_abort("Berry phase: PAO angular momentum too high (limit 3) ", lmax_pao)
    reach = two*maxval(rmax_sp)
    ! Lattice vectors needed: |tau_b + A L - tau_a| < reach requires
    ! |s_b,i - s_a,i + L_i| < reach |row_i(A^-1)| in fractional coordinates s
    ! (atoms need not be inside the cell)
    fmin = BIG
    fmax = -BIG
    do a = 1, ni_in_cell
       f = matmul(lat_vec_inv, atom_coord(:,a))
       fmin = min(fmin, f)
       fmax = max(fmax, f)
    end do
    do i = 1, 3
       nmax(i) = ceiling(reach*sqrt(dot_product(lat_vec_inv(i,:),lat_vec_inv(i,:))) + fmax(i) - fmin(i))
    end do
    ! Couplings G from a quadrature on the sphere (Gauss-Legendre in cos(theta),
    ! uniform in phi), exact for the products of harmonics needed here
    allocate(xq(nth), wq(nth), ylm((lang+1)**2, nth*nph))
    call gauss_legendre(nth, xq, wq)
    allocate(gnt((lmax_pao+1)**2,(lmax_pao+1)**2,(lang+1)**2))
    gnt = zero
    p = 0
    do i = 1, nth
       do j = 1, nph
          p = p + 1
          theta = acos(xq(i))
          phi = twopi*real(j-1,double)/real(nph,double)
          do l = 0, lang
             do k = -l, l
                ylm(l*l+l+k+1,p) = re_sph_hrmnc(l,k,theta,phi)
             end do
          end do
          w = wq(i)*twopi/real(nph,double)
          do i3 = 1, (lang+1)**2
             do i2 = 1, (lmax_pao+1)**2
                do i1 = 1, (lmax_pao+1)**2
                   gnt(i1,i2,i3) = gnt(i1,i2,i3) + w*ylm(i1,p)*ylm(i2,p)*ylm(i3,p)
                end do
             end do
          end do
       end do
    end do
    where(abs(gnt)<1.0e-12_double) gnt = zero
    ! Radial transforms on the k grid
    allocate(tS(n_species,0:lmax_pao,nzmax))
    tS = 0
    nt = 0
    do sp = 1, n_species
       do l = 0, pao(sp)%greatest_angmom
          do nz = 1, pao(sp)%angmom(l)%n_zeta_in_angmom
             nt = nt + 1
             tS(sp,l,nz) = nt
          end do
       end do
    end do
    ! k grid: 801 points up to kmax (dk = 0.05/bohr), refined for long pair
    ! distances so that dk*d_max <= 1 rad (at least six points per period of
    ! j_L(kd)); an odd number of points for Simpson's rule
    nk = 801
    if(reach*kmax/real(nk-1,double)>one) then
       nk = ceiling(reach*kmax) + 1
       if(mod(nk,2)==0) nk = nk + 1
    end if
    allocate(ft(nk,nt), kk(nk), wk(nk), rr(nrad), wr(nrad), Ar(nrad))
    dk = kmax/real(nk-1,double)
    do k = 1, nk
       kk(k) = dk*real(k-1,double)
    end do
    call simpson_weights(nk, dk, wk)
    do sp = 1, n_species
       do l = 0, pao(sp)%greatest_angmom
          do nz = 1, pao(sp)%angmom(l)%n_zeta_in_angmom
             rc = pao(sp)%angmom(l)%zeta(nz)%cutoff
             dr = rc/real(nrad-1,double)
             call simpson_weights(nrad, dr, wr)
             del_r = rc/real(pao(sp)%angmom(l)%zeta(nz)%length-1,double)
             do i = 1, nrad
                rr(i) = dr*real(i-1,double)
                Ar(i) = pao_radial(sp,l,nz,rr(i),del_r)*rr(i)**l
             end do
             do k = 1, nk
                val = zero
                do i = 1, nrad
                   val = val + wr(i)*rr(i)**2*Ar(i)*sph_bessel(l, kk(k)*rr(i))
                end do
                ft(k,tS(sp,l,nz)) = val
             end do
          end do
       end do
    end do
    ! Radial integrals I_L(d) = int k^2 At(k) Bt(k) j_L(kd) dk for every pair of
    ! transforms and every L up to 2 lmax, by one matrix product per L
    nd = int(reach/dd) + 4
    ncol = nt*nt
    lt = 2*lmax_pao
    mb_tab = 8.0_double*real(nd,double)*real(ncol,double)*real(lt+1,double)/1.0e6_double
    mb_work = 8.0_double*(real(nd,double)*real(nk,double) + real(nk,double)*real(ncol,double))/1.0e6_double
    call check_memory(mem_base + mb_tab + mb_work, "radial tables of the overlap matrix")
    allocate(jl(nd,nk), wcol(nk,ncol), tabI(nd,ncol,0:lt), STAT=stat)
    if(stat/=0) call cq_abort("Berry phase: cannot allocate the radial tables of the overlap matrix ", nd, ncol)
    do k = 1, nk
       do tb = 1, nt
          do ta = 1, nt
             wcol(k, ta + (tb-1)*nt) = wk(k)*kk(k)**2*ft(k,ta)*ft(k,tb)
          end do
       end do
    end do
    do LL = 0, lt
       do k = 1, nk
          do j = 1, nd
             jl(j,k) = sph_bessel(LL, kk(k)*dd*real(j-1,double))
          end do
       end do
       call dgemm('N','N', nd, ncol, nk, one, jl, nd, wcol, nk, zero, tabI(1,1,LL), nd)
    end do
    deallocate(jl, wcol)
    ! Pairs of atoms and lattice vectors within range: count, then store
    do pass = 1, 2
       id = 0
       r_el = zero
       do i3 = -nmax(3), nmax(3)
          do i2 = -nmax(2), nmax(2)
             do i1 = -nmax(1), nmax(1)
                do b = 1, ni_in_cell
                   do a = 1, ni_in_cell
                      d = atom_coord(:,b) + matmul(lat_vec, real((/i1,i2,i3/),double)) - atom_coord(:,a)
                      if(sqrt(dot_product(d,d)) >= rmax_sp(species_glob(a)) + rmax_sp(species_glob(b))) cycle
                      id = id + 1
                      if(pass==2) then
                         pr_a(id) = a
                         pr_b(id) = b
                         pr_d(:,id) = d
                         pr_off(id) = nint(r_el)
                      end if
                      r_el = r_el + real(bnp(a)*bnp(b),double)
                   end do
                end do
             end do
          end do
       end do
       if(pass==1) then
          n_pair = id
          if(n_pair==0) call cq_abort("Berry phase: no overlapping pairs of basis functions found")
          if(r_el>real(huge(1),double)) call cq_abort("Berry phase: overlap matrix too large for default "// &
               "integer indices ", r_el)
          mb_s = (8.0_double*r_el + 36.0_double*real(n_pair,double))/1.0e6_double
          write(*,fmt='(4x,"Overlap matrix for the orthonormality check: ",i6," PAOs, ",i8," atom pairs; ", &
               &f10.1," MB, radial tables ",f10.1," MB (",f10.1," MB while built)")') nb, n_pair, mb_s, mb_tab, &
               mb_tab + mb_work
          call check_memory(mem_base + mb_tab + mb_s, "overlap matrix")
          allocate(pr_a(n_pair), pr_b(n_pair), pr_d(3,n_pair), pr_off(n_pair), Sblk(nint(r_el)), STAT=stat)
          if(stat/=0) call cq_abort("Berry phase: cannot allocate the overlap matrix ", n_pair)
          Sblk = zero
       end if
    end do
    ! Matrix elements of every pair
    do id = 1, n_pair
       a = pr_a(id)
       b = pr_b(id)
       d = pr_d(:,id)
       dist = sqrt(dot_product(d,d))
       call convert_basis(d(1),d(2),d(3),dist,theta,phi)
       do LL = 0, lang
          do MM = -LL, LL
             ylmd(LL*LL+LL+MM) = re_sph_hrmnc(LL,MM,theta,phi)
          end do
       end do
       nua = 0
       do la = 0, pao(species_glob(a))%greatest_angmom
          do nza = 1, pao(species_glob(a))%angmom(la)%n_zeta_in_angmom
             do ma = -la, la
                nua = nua + 1
                mub = 0
                do lb = 0, pao(species_glob(b))%greatest_angmom
                   do nzb = 1, pao(species_glob(b))%angmom(lb)%n_zeta_in_angmom
                      do mb = -lb, lb
                         mub = mub + 1
                         ! Orbitals whose supports do not overlap: exactly zero
                         if(dist >= pao(species_glob(a))%angmom(la)%zeta(nza)%cutoff + &
                              pao(species_glob(b))%angmom(lb)%zeta(nzb)%cutoff) cycle
                         Sblk(pr_off(id) + nua + (mub-1)*bnp(a)) = two_centre(tS(species_glob(a),la,nza), &
                              la, la*la+la+ma+1, tS(species_glob(b),lb,nzb), lb, lb*lb+lb+mb+1)
                      end do
                   end do
                end do
             end do
          end do
       end do
    end do
    deallocate(tS, ft, kk, wk, rr, wr, Ar, xq, wq, ylm, gnt, rmax_sp, tabI)
    return

  contains

    ! <f_ta Y_lm1 | f_tb Y_lm2 (. - d)> from the tables, at the current d
    real(double) function two_centre(ta, l1, lm1, tb, l2, lm2)
      integer, intent(in) :: ta, l1, lm1, tb, l2, lm2
      integer :: L3, M3, col, jd
      real(double) :: sumv, t
      two_centre = zero
      col = ta + (tb-1)*nt
      ! cubic interpolation in d through points jd-1..jd+2 (index +1 for d = 0)
      t = dist/dd
      jd = min(max(int(t), 1), nd-3)
      t = t - real(jd,double)
      do L3 = abs(l1-l2), l1+l2, 2
         sumv = zero
         do M3 = -L3, L3
            sumv = sumv + gnt(lm1, lm2, L3*L3+L3+M3+1)*ylmd(L3*L3+L3+M3)
         end do
         two_centre = two_centre + 8.0_double*real((-1)**((l1-l2-L3)/2),double)*sumv* &
              lagrange4(tabI(jd:jd+3,col,L3), t)
      end do
    end function two_centre

  end subroutine build_overlap_pairs

  ! -----------------------------------------------------------
  ! Subroutine check_orthonormality
  ! -----------------------------------------------------------
  !
  ! The occupied bands must be orthonormal, C^H S(k) C = 1, with the overlap
  ! matrix S of the atomic positions and PAOs read here.  Coefficients from a
  ! run with other positions are not, although their eigenvalues can agree
  ! with eigenvalues.dat (files of the two runs mixed up together, or
  ! structures related by symmetry, such as +/- displacements from a centre of
  ! inversion).  The measure is the spectral norm of C^H S C - 1 (its largest
  ! |eigenvalue|): a wrong position of one atom is a local error, which single
  ! matrix elements between extended bands would dilute in a large cell.  S is
  ! the two-centre (analytic) one, so the test does not depend on the
  ! real-space grid.  Every k-point in the files is tested; the job stops above
  ! Process.BerryOrthoTolerance.  It is a consistency check, not a proof of
  ! origin: a run with the same positions and PAOs but other settings, or
  ! shifted as a whole, passes.
  !
  subroutine check_orthonormality(mem_base, nocc)

    use numbers
    use local, only: nkp, kx, ky, kz, evec_coeff, band_full_to_active, berry_ortho_tol
    use global_module, only: nspin, ni_in_cell
    use GenComms, only: cq_abort

    implicit none

    real(double), intent(in) :: mem_base   ! memory in use already (MB)
    integer, dimension(2), intent(in) :: nocc

    integer :: i, i_spin, i_kp, n, stat, id, a, b, na, mu, o, info
    integer, dimension(2) :: where_worst
    real(double) :: dev, worst, t, mb
    real(double), dimension(3) :: kvec
    complex(double_cplx) :: ph
    real(double), allocatable, dimension(:) :: ev, rwork
    complex(double_cplx), allocatable, dimension(:) :: work
    complex(double_cplx), allocatable, dimension(:,:) :: C, SC, M
    character(len=60) :: loc

    call build_overlap_pairs(mem_base)
    n = maxval(nocc(1:nspin))
    mb = 8.0_double*real(size(Sblk),double) + 36.0_double*real(n_pair,double) + &
         16.0_double*(two*real(nb,double) + real(n,double))*real(n,double)
    call check_memory(mem_base + mb/1.0e6_double, "orthonormality check")
    worst = zero
    where_worst = 1
    do i_spin = 1, nspin
       n = nocc(i_spin)
       allocate(C(nb,n), SC(nb,n), M(n,n), ev(n), rwork(3*n), work(2*n), STAT=stat)
       if(stat/=0) call cq_abort("Berry phase: cannot allocate the orthonormality check ", nb, n)
       do i_kp = 1, nkp
          write(loc,'("spin ",i1,", k-point ",i6," of eigenvalues.dat")') i_spin, i_kp
          do i = 1, n
             do a = 1, ni_in_cell
                C(boff(a)+1:boff(a)+bnp(a),i) = &
                     evec_coeff(1:bnp(a), a, band_full_to_active(i), i_kp, i_spin)
             end do
          end do
          ! S(k) C from the pair blocks, with the phases k.(tau_b + A L - tau_a)
          ! of the Bloch sums
          kvec = (/kx(i_kp), ky(i_kp), kz(i_kp)/)
          SC = cmplx(zero,zero,double_cplx)
          do id = 1, n_pair
             a = pr_a(id)
             b = pr_b(id)
             na = bnp(a)
             t = dot_product(kvec, pr_d(:,id))
             ph = cmplx(cos(t),sin(t),double_cplx)
             do i = 1, n
                do mu = 1, bnp(b)
                   o = pr_off(id) + (mu-1)*na
                   SC(boff(a)+1:boff(a)+na,i) = SC(boff(a)+1:boff(a)+na,i) + ph*C(boff(b)+mu,i)*Sblk(o+1:o+na)
                end do
             end do
          end do
          call zgemm('C','N', n, n, nb, cmplx(one,zero,double_cplx), C, nb, SC, nb, &
               cmplx(zero,zero,double_cplx), M, n)
          do i = 1, n
             M(i,i) = M(i,i) - cmplx(one,zero,double_cplx)
          end do
          ! The location is in the messages: stdout can be lost at an abort
          if(.not.all(abs(M)<=huge(dev))) call cq_abort("Berry phase: C^H S C is not a finite number, "//trim(loc))
          call zheev('N', 'U', n, M, n, ev, work, 2*n, rwork, info)
          if(info/=0) call cq_abort("Berry phase: zheev failed in the orthonormality check, "//trim(loc), info)
          dev = maxval(abs(ev))
          if(dev>worst) then
             worst = dev
             where_worst = (/i_spin, i_kp/)
          end if
       end do
       deallocate(C, SC, M, ev, rwork, work)
    end do
    deallocate(Sblk, pr_a, pr_b, pr_d, pr_off, boff, bnp)
    write(loc,'("spin ",i1,", k-point ",i6," of eigenvalues.dat")') where_worst
    write(*,fmt='(4x,"Orthonormality of the occupied bands: |C^H S C - 1| ",es10.3," (",a,"; limit ",es10.3,")")') &
         worst, trim(loc), berry_ortho_tol
    if(worst>berry_ortho_tol) call cq_abort("Berry phase: the occupied bands are not orthonormal with the "// &
         "atomic positions and PAOs read here ("//trim(loc)//"). Check that Process*WF.dat, eigenvalues.dat, the "// &
         "coordinates and the ion files are from the same run. |C^H S C - 1|, Process.BerryOrthoTolerance: ", &
         worst, berry_ortho_tol)
    return
  end subroutine check_orthonormality

  ! Cubic Lagrange interpolation on four equally spaced points y(1..4) at
  ! fractional position t from point 2 (t in [0,1))
  real(double) function lagrange4(y, t)
    use numbers
    real(double), dimension(4), intent(in) :: y
    real(double), intent(in) :: t
    real(double) :: u
    u = t + one   ! position from point 1
    lagrange4 = -y(1)*(u-one)*(u-two)*(u-three)/six + y(2)*u*(u-two)*(u-three)/two &
         - y(3)*u*(u-one)*(u-three)/two + y(4)*u*(u-one)*(u-two)/six
  end function lagrange4

  ! Value of the PAO radial table (without r^l) at r, as evaluate_pao does
  real(double) function pao_radial(sp, l, nz, r, del_r)
    use numbers
    use pao_format, only: pao
    integer, intent(in) :: sp, l, nz
    real(double), intent(in) :: r, del_r
    integer :: j, npts
    real(double) :: a, b, c, d, rr
    npts = pao(sp)%angmom(l)%zeta(nz)%length
    j = floor(r/del_r) + 1
    pao_radial = zero
    if(j+1<=npts) then
       rr = real(j,double)*del_r
       a = (rr - r)/del_r
       b = one - a
       c = a*(a*a - one)*del_r*del_r/six
       d = b*(b*b - one)*del_r*del_r/six
       pao_radial = a*pao(sp)%angmom(l)%zeta(nz)%table(j) + b*pao(sp)%angmom(l)%zeta(nz)%table(j+1) + &
            c*pao(sp)%angmom(l)%zeta(nz)%table2(j) + d*pao(sp)%angmom(l)%zeta(nz)%table2(j+1)
    end if
  end function pao_radial

  ! Spherical Bessel function j_l(x): series for small x, upward recursion otherwise
  real(double) function sph_bessel(l, x)
    use numbers
    integer, intent(in) :: l
    real(double), intent(in) :: x
    integer :: n, i
    real(double) :: j0, j1, j2, term, sumv, x2, df
    if(x < real(l,double) + one) then
       ! x^l/(2l+1)!! sum_n (-x^2/2)^n / (n! (2l+3)(2l+5)...(2l+2n+1))
       df = one
       do i = 1, l
          df = df*real(2*i+1,double)
       end do
       x2 = half*x*x
       term = one
       sumv = one
       do n = 1, 40
          term = -term*x2/(real(n,double)*real(2*l+2*n+1,double))
          sumv = sumv + term
          if(abs(term) < 1.0e-17_double*abs(sumv)) exit
       end do
       sph_bessel = sumv*x**l/df
    else
       j0 = sin(x)/x
       if(l==0) then
          sph_bessel = j0
          return
       end if
       j1 = sin(x)/(x*x) - cos(x)/x
       do i = 1, l-1
          j2 = real(2*i+1,double)/x*j1 - j0
          j0 = j1
          j1 = j2
       end do
       sph_bessel = j1
    end if
  end function sph_bessel

  ! Simpson weights for n (odd, >= 3) equally spaced points
  subroutine simpson_weights(n, h, w)
    use numbers
    use GenComms, only: cq_abort
    integer, intent(in) :: n
    real(double), intent(in) :: h
    real(double), dimension(n), intent(out) :: w
    integer :: i
    if(n<3 .or. mod(n,2)==0) call cq_abort("simpson_weights: need an odd number of points >= 3 ", n)
    w = zero
    do i = 1, n
       if(i==1 .or. i==n) then
          w(i) = h/three
       else if(mod(i,2)==0) then
          w(i) = four*h/three
       else
          w(i) = two*h/three
       end if
    end do
  end subroutine simpson_weights

  ! Gauss-Legendre nodes and weights on [-1,1]
  subroutine gauss_legendre(n, x, w)
    use numbers
    integer, intent(in) :: n
    real(double), dimension(n), intent(out) :: x, w
    integer :: i, j, it
    real(double) :: z, z1, p1, p2, p3, pp
    do i = 1, (n+1)/2
       z = cos(pi*(real(i,double)-0.25_double)/(real(n,double)+half))
       do it = 1, 100
          p1 = one
          p2 = zero
          do j = 1, n
             p3 = p2
             p2 = p1
             p1 = (real(2*j-1,double)*z*p2 - real(j-1,double)*p3)/real(j,double)
          end do
          pp = real(n,double)*(z*p1 - p2)/(z*z - one)
          z1 = z
          z = z1 - p1/pp
          if(abs(z-z1) < 1.0e-15_double) exit
       end do
       x(i) = -z
       x(n+1-i) = z
       w(i) = two/((one - z*z)*pp*pp)
       w(n+1-i) = w(i)
    end do
  end subroutine gauss_legendre

  ! -----------------------------------------------------------
  ! Subroutine init_run
  ! -----------------------------------------------------------
  subroutine init_run(run, lat, mesh, nspin)

    use numbers

    implicit none

    type(berry_run), intent(inout) :: run
    real(double), dimension(3,3), intent(in) :: lat
    integer, dimension(3), intent(in) :: mesh
    integer, intent(in) :: nspin

    call set_run_lattice(run, lat)
    run%mesh = mesh
    run%nspin = nspin
    if(nspin==1) then
       run%spin_factor = two
    else
       run%spin_factor = one
    end if
    run%dir(:)%nstr = 0
    return
  end subroutine init_run

  ! -----------------------------------------------------------
  ! Subroutine set_run_lattice
  ! -----------------------------------------------------------
  subroutine set_run_lattice(run, lat)

    use global_module, only: invert_3x3
    use GenComms, only: cq_abort

    implicit none

    type(berry_run), intent(inout) :: run
    real(double), dimension(3,3), intent(in) :: lat

    real(double) :: det

    run%lat = lat
    call invert_3x3(lat, run%lat_inv, det)
    if(abs(det)<1.0e-12_double) call cq_abort("Berry phase: singular lattice")
    run%volume = abs(det)
    return
  end subroutine set_run_lattice

  ! -----------------------------------------------------------
  ! Function axis_aligned
  ! -----------------------------------------------------------
  !
  ! True when every a_alpha is along the Cartesian axis alpha: then the
  ! Cartesian component alpha of P needs only the strings along b_alpha
  !
  logical function axis_aligned(lat)

    use numbers

    implicit none

    real(double), dimension(3,3), intent(in) :: lat

    integer :: i, j

    axis_aligned = .true.
    do j = 1, 3
       do i = 1, 3
          if(i/=j .and. abs(lat(i,j))>1.0e-10_double*maxval(abs(lat))) axis_aligned = .false.
       end do
    end do
  end function axis_aligned

  ! -----------------------------------------------------------
  ! Subroutine reduced_to_cartesian
  ! -----------------------------------------------------------
  !
  ! Cartesian vector P = (1/Omega) sum_alpha pi_alpha a_alpha from reduced
  ! components pi_alpha (units of e).  Component i is known (ok(i)) when all
  ! three pi_alpha are, or, for an axis-aligned cell, when pi_i is.
  !
  subroutine reduced_to_cartesian(run, red, have, cart, ok)

    use numbers

    implicit none

    type(berry_run), intent(in) :: run
    real(double), dimension(3), intent(in) :: red
    logical, dimension(3), intent(in) :: have
    real(double), dimension(3), intent(out) :: cart
    logical, dimension(3), intent(out) :: ok

    integer :: i

    cart = zero
    if(all(have)) then
       cart = matmul(run%lat, red)/run%volume
       ok = .true.
    else if(axis_aligned(run%lat)) then
       do i = 1, 3
          if(have(i)) cart(i) = run%lat(i,i)*red(i)/run%volume
       end do
       ok = have
    else
       ok = .false.
    end if
    return
  end subroutine reduced_to_cartesian

  ! -----------------------------------------------------------
  ! Subroutine min_image
  ! -----------------------------------------------------------
  !
  ! Shortest lattice-equivalent of the displacement du, exact for any
  ! lattice basis (the bounded search of mic_vector in the main code).
  ! Fractional rounding gives a first candidate v0; a translation n can only
  ! do better if |f_i - n_i| <= |row_i(A^-1)| |v0| (f = A^-1 du), so the
  ! search over that integer box is exhaustive.  du is changed only by
  ! subtracting whole lattice vectors.
  !
  subroutine min_image(run, du)

    use numbers
    use GenComms, only: cq_abort

    implicit none

    type(berry_run), intent(in) :: run
    real(double), dimension(3), intent(inout) :: du

    integer :: i, n1, n2, n3
    integer, dimension(3) :: lo, hi
    real(double) :: best_sq, trial_sq, bound
    real(double), dimension(3) :: f, n, best, trial, rlo, rhi

    f = matmul(run%lat_inv, du)
    if(any(abs(f)>1.0e6_double)) call cq_abort("Berry phase: displacement of more than 10^6 lattice "// &
         "vectors in the minimum-image search")
    n = anint(f)
    best = du
    if(any(n/=zero)) best = du - matmul(run%lat, n)
    best_sq = dot_product(best, best)
    do i = 1, 3
       bound = sqrt(best_sq*dot_product(run%lat_inv(i,:), run%lat_inv(i,:)))
       rlo(i) = f(i) - bound - 1.0e-9_double
       rhi(i) = f(i) + bound + 1.0e-9_double
    end do
    ! Size of the box from the real bounds, before any conversion to integer
    if(product(rhi - rlo + one)>1.0e7_double) call cq_abort( &
         "Berry phase: lattice basis too skewed for the minimum-image search; use a reduced cell")
    lo = ceiling(rlo)
    hi = floor(rhi)
    do n3 = lo(3), hi(3)
       do n2 = lo(2), hi(2)
          do n1 = lo(1), hi(1)
             if(all((/n1,n2,n3/)==nint(n))) cycle
             trial = du - matmul(run%lat, real((/n1,n2,n3/),double))
             trial_sq = dot_product(trial, trial)
             if(trial_sq < best_sq - 1.0e-12_double*max(one,best_sq)) then
                best = trial
                best_sq = trial_sq
             end if
          end do
       end do
    end do
    du = best
    return
  end subroutine min_image

  ! -----------------------------------------------------------
  ! Subroutine average_strings
  ! -----------------------------------------------------------
  !
  ! Average of string phases (units of 2pi) defined modulo 1.  The strings
  ! form an n1 x n2 grid in k_perp (string index (i1-1)*n2 + i2, as written
  ! by process_berry).  The phases are unwrapped along the grid: each string
  ! is put on the branch nearest its already-placed neighbour (along i2 in the
  ! first row, then along i1).  Every pair of neighbouring strings, including
  ! the periodic ones, is then checked: max_jump is the largest phase change
  ! between neighbours after unwrapping.  If it reaches 1/2 the unwrapping
  ! depends on the path (or the phases wind), no single branch exists and
  ! ok = .false.  Returns the mean and the spread about it.
  !
  subroutine average_strings(x, n1, n2, xbar, spread, max_jump, ok)

    use numbers

    implicit none

    real(double), dimension(:), intent(in) :: x
    integer, intent(in) :: n1, n2
    real(double), intent(out) :: xbar, spread, max_jump
    logical, intent(out) :: ok

    integer :: i1, i2, m1, m2, n
    real(double), allocatable, dimension(:,:) :: y

    n = size(x)
    if(n1*n2/=n .or. n<1) then
       ! Not a grid: unwrap along the list
       m1 = 1
       m2 = n
    else
       m1 = n1
       m2 = n2
    end if
    allocate(y(m2,m1))
    y = reshape(x, (/m2,m1/))
    do i2 = 2, m2
       y(i2,1) = y(i2,1) - anint(y(i2,1) - y(i2-1,1))
    end do
    do i1 = 2, m1
       do i2 = 1, m2
          y(i2,i1) = y(i2,i1) - anint(y(i2,i1) - y(i2,i1-1))
       end do
    end do
    max_jump = zero
    do i1 = 1, m1
       do i2 = 1, m2
          if(m2>1) max_jump = max(max_jump, abs(y(1+mod(i2,m2),i1) - y(i2,i1)))
          if(m1>1) max_jump = max(max_jump, abs(y(i2,1+mod(i1,m1)) - y(i2,i1)))
       end do
    end do
    ok = max_jump < half - 1.0e-8_double
    xbar = sum(y)/real(n,double)
    spread = maxval(abs(y - xbar))
    deallocate(y)
    return
  end subroutine average_strings

  ! -----------------------------------------------------------
  ! Subroutine report_polarisation
  ! -----------------------------------------------------------
  subroutine report_polarisation(run)

    use numbers
    use units, only: BohrToAng, eVToJ
    use GenComms, only: cq_warn

    implicit none

    type(berry_run), intent(in) :: run

    integer :: alpha, i_spin, i, p1, p2
    logical, dimension(3) :: have, ok
    logical :: ok_br, ok_all, undetermined
    real(double) :: xbar, spread, max_jump, fac_C, pel, pion, ptot, pq, pred, alen
    real(double), dimension(3) :: red_el, red_ion, red_tot, cart_el, cart_ion, cart_tot, cart_mod
    character(len=*), parameter :: sub_name = "report_polarisation"

    fac_C = eVToJ/(BohrToAng*1.0e-10_double)**2  ! e/bohr^2 -> C/m^2
    write(*,fmt='(/4x,"Polarisation (electronic, ionic, total)")')
    write(*,fmt='(4x,"Cell volume ",f16.6," bohr^3; spin factor ",f4.1)') run%volume, run%spin_factor
    write(*,fmt='(4x,"Direction alpha: strings along b_alpha; values are pi_alpha |a_alpha|/Omega, the")')
    write(*,fmt='(4x,"contribution along a_alpha (P = sum_alpha pi_alpha a_alpha/Omega; for an")')
    write(*,fmt='(4x,"orthorhombic cell, the Cartesian component alpha)")')
    have = run%dir(:)%nstr>0
    red_el = zero
    do alpha = 1, 3
       ! Reduced ionic polarisation sum_I Z_I s_I,alpha (fractional coordinates)
       red_ion(alpha) = zero
       do i = 1, run%natoms
          red_ion(alpha) = red_ion(alpha) + run%zion(i)*dot_product(run%lat_inv(alpha,:), run%pos(:,i))
       end do
    end do
    undetermined = .false.
    do alpha = 1, 3
       if(.not.have(alpha)) cycle
       alen = sqrt(dot_product(run%lat(:,alpha), run%lat(:,alpha)))
       p1 = 1 + mod(alpha,3)
       p2 = 1 + mod(alpha+1,3)
       ok_all = .true.
       do i_spin = 1, run%nspin
          call average_strings(run%dir(alpha)%x(:,i_spin), run%mesh(p1), run%mesh(p2), xbar, spread, &
               max_jump, ok_br)
          write(*,fmt='(/4x,"Direction ",i1," spin ",i1,": mean phase/2pi ",f15.11, &
               &"  spread over strings ",f12.8,"  max change between neighbours ",f12.8)') &
               alpha, i_spin, xbar, spread, max_jump
          if(.not.ok_br) then
             call cq_warn(sub_name, "String phases cannot be put on one branch (neighbouring strings "// &
                  "differ by 1/2 turn or the unwrapping is path dependent): the electronic polarisation "// &
                  "along this direction is undetermined. Direction ", alpha)
             ok_all = .false.
          else if(max_jump>string_spread_warn) then
             call cq_warn(sub_name, "Large Berry-phase change between neighbouring strings; the branch "// &
                  "may be wrong: increase the k-point mesh normal to the direction. Max change ", max_jump)
          end if
          red_el(alpha) = red_el(alpha) - run%spin_factor*xbar
       end do
       write(*,fmt='(4x,"Direction ",i1)') alpha
       if(.not.ok_all) then
          write(*,fmt='(6x,"P electronic and total undetermined (no common branch of the string phases)")')
          have(alpha) = .false.
          undetermined = .true.
          cycle
       end if
       pel = red_el(alpha)*alen/run%volume
       pion = red_ion(alpha)*alen/run%volume
       ptot = pel + pion
       pq = alen/run%volume
       pred = ptot - pq*anint(ptot/pq)
       write(*,fmt='(6x,"P electronic         ",es20.11," e/bohr^2")') pel
       write(*,fmt='(6x,"P ionic              ",es20.11," e/bohr^2")') pion
       write(*,fmt='(6x,"P total              ",es20.11," e/bohr^2",f14.6," C/m^2",f14.6," uC/cm^2")') &
            ptot, ptot*fac_C, ptot*fac_C*100.0_double
       write(*,fmt='(6x,"Quantum e.a/Omega    ",es20.11," e/bohr^2",f14.6," C/m^2",f14.6," uC/cm^2")') &
            pq, pq*fac_C, pq*fac_C*100.0_double
       write(*,fmt='(6x,"P total mod quantum  ",es20.11," e/bohr^2",f14.6," C/m^2",f14.6," uC/cm^2")') &
            pred, pred*fac_C, pred*fac_C*100.0_double
    end do
    ! Cartesian vector
    red_tot = red_el + red_ion
    call reduced_to_cartesian(run, red_el, have, cart_el, ok)
    cart_ion = zero
    do i = 1, run%natoms
       cart_ion = cart_ion + run%zion(i)*run%pos(:,i)
    end do
    cart_ion = cart_ion/run%volume
    call reduced_to_cartesian(run, red_tot, have, cart_tot, ok)
    call reduced_to_cartesian(run, red_tot - anint(red_tot), have, cart_mod, ok)
    if(all(ok)) then
       write(*,fmt='(/4x,"Reduced polarisation pi_alpha (e):    ",3f16.10)') red_tot
       write(*,fmt='(4x,"Cartesian polarisation (x, y, z):")')
       write(*,fmt='(6x,"P electronic         ",3es20.11," e/bohr^2")') cart_el
       write(*,fmt='(6x,"P ionic              ",3es20.11," e/bohr^2")') cart_ion
       write(*,fmt='(6x,"P total              ",3es20.11," e/bohr^2")') cart_tot
       write(*,fmt='(6x,"P total              ",3f20.8," C/m^2")') cart_tot*fac_C
       write(*,fmt='(6x,"P, pi in [-1/2,1/2)  ",3es20.11," e/bohr^2")') cart_mod
       write(*,fmt='(6x,"P, pi in [-1/2,1/2)  ",3f20.8," C/m^2")') cart_mod*fac_C
       do alpha = 1, 3
          write(*,fmt='(6x,"Quantum e.a_",i1,"/Omega  ",3es20.11," e/bohr^2")') alpha, &
               run%lat(:,alpha)/run%volume
       end do
    else if(undetermined) then
       write(*,fmt='(/4x,"No Cartesian polarisation: the string phases have no common branch along a direction.")')
    else if(.not.axis_aligned(run%lat)) then
       write(*,fmt='(/4x,"The Cartesian polarisation of a non-orthorhombic cell needs all three")')
       write(*,fmt='(4x,"directions (Process.BerryDirection 0).")')
    end if
    write(*,fmt='(/4x,"Only polarisation differences between structures with the same cell are physical;")')
    write(*,fmt='(4x,"use Process.Job dpo (mode effective charge) or bec (Born effective charges).")')
    return
  end subroutine report_polarisation

  ! -----------------------------------------------------------
  ! Subroutine write_berry_file
  ! -----------------------------------------------------------
  subroutine write_berry_file(run, filename)

    use input_module, only: io_assign, io_close

    implicit none

    type(berry_run), intent(in) :: run
    character(len=*), intent(in) :: filename

    integer :: lun, i, alpha

    call io_assign(lun)
    open(unit=lun, file=filename, status='replace')
    write(lun,'(a)') '# CONQUEST PostProcessCQ Berry-phase polarisation data (atomic units, bohr)'
    write(lun,'(a)') '# Lattice: a_1, a_2, a_3 (Cartesian); SpeciesLabels: n label_1 .. label_n;'
    write(lun,'(a)') '# Atoms: index species Z_ion x y z (Cartesian);'
    write(lun,'(a)') '# Direction: alpha nstrings (strings along b_alpha); string lines:'
    write(lun,'(a)') '# k_perp(2, fractional) phase/2pi per spin channel in [-1/2,1/2)'
    write(lun,'("BerryFormat ",i4)') berry_format
    write(lun,'("Lattice ",9es25.16)') run%lat
    write(lun,'("NSpin ",i4)') run%nspin
    write(lun,'("SpinFactor ",f6.2)') run%spin_factor
    write(lun,'("Mesh ",3i6)') run%mesh
    write(lun,'("Shift ",3es25.16)') run%shift
    write(lun,'("NOcc ",2i8)') run%nocc(1:run%nspin)
    if(run%nsp>0) then
       ! One record of any length: n, then the labels
       write(lun,'("SpeciesLabels ",i6)', advance='no') run%nsp
       do i = 1, run%nsp
          write(lun,'(1x,a)', advance='no') trim(run%splabel(i))
       end do
       write(lun,'(a)') ''
    end if
    write(lun,'("NAtoms ",i8)') run%natoms
    write(lun,'(a)') 'Atoms'
    do i = 1, run%natoms
       write(lun,'(2i8,f14.8,3es25.16)') i, run%species(i), run%zion(i), run%pos(:,i)
    end do
    do alpha = 1, 3
       if(run%dir(alpha)%nstr==0) cycle
       write(lun,'("Direction ",2i8)') alpha, run%dir(alpha)%nstr
       do i = 1, run%dir(alpha)%nstr
          write(lun,'(2f16.11,2es25.16)') run%dir(alpha)%kperp(:,i), run%dir(alpha)%x(i,1:run%nspin)
       end do
    end do
    write(lun,'(a)') 'End'
    call io_close(lun)
    return
  end subroutine write_berry_file

  ! -----------------------------------------------------------
  ! Subroutine read_berry_file
  ! -----------------------------------------------------------
  !
  ! Reads and validates a data file written by write_berry_file: every
  ! keyword is required once (NOcc and Shift are optional in format 1, for
  ! files from early versions of the orthorhombic branch, and then recorded as
  ! unknown; every version that writes format 2 writes both; SpeciesLabels is
  ! absent from the first format 2 files and stays optional), BerryFormat comes
  ! first, records hold exactly the expected fields, every number must be
  ! readable and finite, and the strings must be those of the mesh, in order.
  !
  subroutine read_berry_file(run, filename)

    use numbers
    use input_module, only: io_assign, io_close
    use GenComms, only: cq_abort

    implicit none

    type(berry_run), intent(inout) :: run
    character(len=*), intent(in) :: filename

    integer :: lun, i, idum, alpha, nstr, ios, fmt_in, nlines
    character(len=8192) :: line   ! SpeciesLabels can be long
    character(len=32) :: key
    logical :: exists, have_cell, have_nspin, have_sf, have_mesh, have_shift, have_atoms, have_nocc
    logical, dimension(3) :: have_dir
    real(double), dimension(3) :: cell
    real(double), dimension(3,3) :: lat

    inquire(file=filename, exist=exists)
    if(.not.exists) call cq_abort("Berry phase: data file not found: "//trim(filename))
    call io_assign(lun)
    open(unit=lun, file=filename, status='old')
    run%natoms = 0
    run%nspin = 0
    run%nocc = 0
    run%dir(:)%nstr = 0
    run%shift = zero
    fmt_in = 0
    nlines = 0
    run%nsp = 0
    have_cell = .false.
    have_nspin = .false.
    have_sf = .false.
    have_mesh = .false.
    have_shift = .false.
    have_nocc = .false.
    have_atoms = .false.
    have_dir = .false.
    do
       read(lun,'(a)',iostat=ios) line
       if(ios/=0) call cq_abort("Berry phase: unexpected end of data file (no End) "//trim(filename))
       line = adjustl(line)
       if(len_trim(line)==0) cycle
       if(line(1:1)=='#') cycle
       key = ' '
       ! A '/' ends a list-directed read early and would leave values unset; a
       ! repeat count (2*0.25) or an empty field (0,,0) would pass the field
       ! count and shift or keep values
       if(index(line,'/')>0) call bad("'/' in record: "//trim(line))
       call no_list_syntax
       read(line,*,iostat=ios) key
       if(ios/=0 .or. len_trim(key)==0) call bad("unreadable keyword line: "//trim(line))
       if(fmt_in==0 .and. trim(key)/='BerryFormat') &
            call bad("BerryFormat must come first, found "//trim(key))
       select case(trim(key))
       case('BerryFormat')
          if(fmt_in/=0) call bad("duplicate BerryFormat")
          call fields(2)
          read(line,*,iostat=ios) key, fmt_in
          if(ios/=0) call bad("unreadable BerryFormat")
          ! Format 3 (and the Overlap record) come from the release branch's matrix routes
          if(fmt_in==3) call cq_abort("Berry phase: "//trim(filename)//" has BerryFormat 3, written by "// &
               "the release branch with Process.BerryOverlap; not supported on the general-cell branch")
          if(fmt_in<1 .or. fmt_in>berry_format) call cq_abort("Berry phase: unknown data file format in "// &
               trim(filename), fmt_in)
       case('Overlap')
          call cq_abort("Berry phase: "//trim(filename)//" has an Overlap record, written by the release "// &
               "branch with Process.BerryOverlap; not supported on the general-cell branch")
       case('Cell')
          ! Format 1: orthorhombic cell lengths along x, y, z
          if(have_cell) call bad("duplicate Cell or Lattice")
          call fields(4)
          read(line,*,iostat=ios) key, cell
          if(ios/=0 .or. .not.all(finite(cell))) call bad("unreadable Cell")
          if(any(cell<=zero)) call bad("cell lengths must be positive")
          lat = zero
          do i = 1, 3
             lat(i,i) = cell(i)
          end do
          call set_run_lattice(run, lat)
          have_cell = .true.
       case('Lattice')
          ! Format 2: lattice vectors a_1, a_2, a_3 (Cartesian)
          if(have_cell) call bad("duplicate Cell or Lattice")
          call fields(10)
          read(line,*,iostat=ios) key, lat
          if(ios/=0 .or. .not.all(finite(reshape(lat,(/9/))))) call bad("unreadable Lattice")
          call set_run_lattice(run, lat)
          have_cell = .true.
       case('SpeciesLabels')
          ! Optional: labels of species 1..n (checked against Conquest_input)
          if(run%nsp/=0) call bad("duplicate SpeciesLabels")
          read(line,*,iostat=ios) key, run%nsp
          if(ios/=0 .or. run%nsp<1) call bad("unreadable SpeciesLabels")
          call fields(2+run%nsp)
          allocate(run%splabel(run%nsp))
          read(line,*,iostat=ios) key, idum, run%splabel
          if(ios/=0) call bad("unreadable SpeciesLabels")
       case('NSpin')
          if(have_nspin) call bad("duplicate NSpin")
          call fields(2)
          read(line,*,iostat=ios) key, run%nspin
          if(ios/=0 .or. run%nspin<1 .or. run%nspin>2) call bad("NSpin must be 1 or 2")
          have_nspin = .true.
       case('SpinFactor')
          if(have_sf) call bad("duplicate SpinFactor")
          if(.not.have_nspin) call bad("SpinFactor before NSpin")
          call fields(2)
          read(line,*,iostat=ios) key, run%spin_factor
          if(ios/=0 .or. .not.finite(run%spin_factor)) call bad("unreadable SpinFactor")
          if(abs(run%spin_factor-real(3-run%nspin,double))>1.0e-8_double) &
               call bad("SpinFactor must be 2 for NSpin 1 and 1 for NSpin 2")
          have_sf = .true.
       case('Mesh')
          if(have_mesh) call bad("duplicate Mesh")
          call fields(4)
          read(line,*,iostat=ios) key, run%mesh
          if(ios/=0 .or. any(run%mesh<1)) call bad("Mesh must hold three positive integers")
          have_mesh = .true.
       case('Shift')
          if(have_shift) call bad("duplicate Shift")
          call fields(4)
          read(line,*,iostat=ios) key, run%shift
          if(ios/=0 .or. .not.all(finite(run%shift))) call bad("unreadable Shift")
          have_shift = .true.
       case('NOcc')
          if(have_nocc) call bad("duplicate NOcc")
          if(.not.have_nspin) call bad("NOcc before NSpin")
          call fields(1+run%nspin)
          read(line,*,iostat=ios) key, run%nocc(1:run%nspin)
          if(ios/=0 .or. any(run%nocc(1:run%nspin)<1)) call bad("NOcc must hold one positive integer per spin")
          have_nocc = .true.
       case('NAtoms')
          if(run%natoms/=0) call bad("duplicate NAtoms")
          call fields(2)
          read(line,*,iostat=ios) key, run%natoms
          if(ios/=0 .or. run%natoms<1) call bad("NAtoms must be a positive integer")
          allocate(run%species(run%natoms), run%zion(run%natoms), run%pos(3,run%natoms))
       case('Atoms')
          if(run%natoms==0) call bad("Atoms before NAtoms")
          if(have_atoms) call bad("duplicate Atoms block")
          call fields(1)
          do i = 1, run%natoms
             ! One record per atom, exactly six fields
             read(lun,'(a)',iostat=ios) line
             if(ios/=0) call bad("truncated Atoms block")
             if(index(line,'/')>0) call bad("'/' in Atoms block")
             call no_list_syntax
             call fields(6)
             read(line,*,iostat=ios) idum, run%species(i), run%zion(i), run%pos(:,i)
             if(ios/=0) call bad("unreadable line in Atoms block")
             if(idum/=i .or. run%species(i)<1) call bad("bad atom index or species in Atoms block")
             if(.not.finite(run%zion(i)) .or. .not.all(finite(run%pos(:,i)))) &
                  call bad("non-finite value in Atoms block")
          end do
          have_atoms = .true.
       case('Direction')
          if(.not.(have_nspin .and. have_mesh)) call bad("Direction before NSpin or Mesh")
          call fields(3)
          read(line,*,iostat=ios) key, alpha, nstr
          if(ios/=0) call bad("unreadable Direction line")
          if(alpha<1 .or. alpha>3) call bad("Direction index must be 1, 2 or 3")
          if(have_dir(alpha)) call bad("duplicate Direction")
          if(nstr<1 .or. real(nstr,double)/=real(run%mesh(1+mod(alpha,3)),double)* &
               real(run%mesh(1+mod(alpha+1,3)),double)) call bad("number of strings does not match Mesh")
          run%dir(alpha)%nstr = nstr
          allocate(run%dir(alpha)%kperp(2,nstr), run%dir(alpha)%x(nstr,run%nspin))
          do i = 1, nstr
             ! One record per string: k_perp(2) and one phase per spin
             read(lun,'(a)',iostat=ios) line
             if(ios/=0) call bad("truncated string list")
             if(index(line,'/')>0) call bad("'/' in string list")
             call no_list_syntax
             call fields(2+run%nspin)
             read(line,*,iostat=ios) run%dir(alpha)%kperp(:,i), run%dir(alpha)%x(i,1:run%nspin)
             if(ios/=0) call bad("unreadable line in string list")
             if(.not.all(finite(run%dir(alpha)%kperp(:,i))) .or. &
                  .not.all(finite(run%dir(alpha)%x(i,1:run%nspin)))) call bad("non-finite string phase")
          end do
          have_dir(alpha) = .true.
       case('End')
          call fields(1)
          ! Nothing but blank and comment lines may follow
          do
             read(lun,'(a)',iostat=ios) line
             if(ios<0) exit
             if(ios>0) call bad("unreadable line after End")
             line = adjustl(line)
             if(len_trim(line)>0 .and. line(1:1)/='#') call bad("record after End: "//trim(line))
          end do
          exit
       case default
          call bad("unknown keyword "//trim(key))
       end select
    end do
    call io_close(lun)
    if(.not.(have_cell .and. have_nspin .and. have_sf .and. have_mesh .and. have_atoms)) &
         call bad("missing Cell/Lattice, NSpin, SpinFactor, Mesh or Atoms")
    if(.not.any(have_dir)) call bad("no Direction data")
    if(fmt_in>=2 .and. .not.(have_shift .and. have_nocc)) &
         call bad("Shift or NOcc record missing (required in format 2)")
    do alpha = 1, 3
       if(have_dir(alpha)) call check_strings(alpha)
    end do
    if(run%nsp>0 .and. any(run%species>run%nsp)) call bad("species index above SpeciesLabels")
    run%have_nocc = have_nocc
    run%have_shift = have_shift
    return

  contains

    subroutine bad(msg)
      character(len=*), intent(in) :: msg
      call cq_abort("Berry phase: invalid data file "//trim(filename)//": "//msg)
    end subroutine bad

    ! The strings must form the mesh normal to b_a, in the order written
    ! by process_berry (a repeated or missing string would change the average).
    ! Without a Shift record the mesh is counted from the first string.
    subroutine check_strings(a)
      integer, intent(in) :: a
      integer :: i1, i2, p1, p2, n1, n2, j
      real(double), dimension(2) :: first, diff
      p1 = 1 + mod(a,3)
      p2 = 1 + mod(a+1,3)
      n1 = run%mesh(p1)
      n2 = run%mesh(p2)
      first = run%dir(a)%kperp(:,1)
      if(have_shift) first = (/ real(1-n1,double)/real(2*n1,double) + run%shift(p1), &
           real(1-n2,double)/real(2*n2,double) + run%shift(p2) /)
      do i1 = 1, n1
         do i2 = 1, n2
            j = (i1-1)*n2 + i2
            diff = run%dir(a)%kperp(:,j) - first - &
                 (/ real(i1-1,double)/real(n1,double), real(i2-1,double)/real(n2,double) /)
            if(any(abs(diff-anint(diff))>1.0e-6_double)) call bad("k_perp of the strings is not the "// &
                 "mesh normal to the direction, in order (Direction block)")
         end do
      end do
    end subroutine check_strings

    ! The current record must hold exactly n fields (blanks or commas separate)
    subroutine fields(n)
      integer, intent(in) :: n
      integer :: k, nf
      logical :: in_field, sep
      nf = 0
      in_field = .false.
      do k = 1, len_trim(line)
         sep = line(k:k)==' ' .or. line(k:k)==',' .or. line(k:k)==char(9)
         if(.not.sep .and. .not.in_field) nf = nf + 1
         in_field = .not.sep
      end do
      if(nf/=n) call bad("wrong number of fields in record: "//trim(line))
    end subroutine fields

    ! Stop on a comma (an empty field between commas, 0,,0, passes the field
    ! count and leaves a value unset; the writer uses blanks only) and on a
    ! field of the form r*c or r* (list-directed repeat count)
    subroutine no_list_syntax
      integer :: k, nd
      logical :: sep
      if(index(line,',')>0) call bad("',' in record: "//trim(line))
      nd = 0   ! digits since the start of the field; -1 once it has another character
      do k = 1, len_trim(line)
         sep = line(k:k)==' ' .or. line(k:k)==',' .or. line(k:k)==char(9)
         if(sep) then
            nd = 0
         else if(nd>=0 .and. line(k:k)>='0' .and. line(k:k)<='9') then
            nd = nd + 1
         else if(nd>0 .and. line(k:k)=='*') then
            call bad("repeat count (r*value) in record: "//trim(line))
         else
            nd = -1
         end if
      end do
    end subroutine no_list_syntax

    elemental logical function finite(v)
      real(double), intent(in) :: v
      finite = (v==v) .and. abs(v)<=huge(v)
    end function finite

  end subroutine read_berry_file

  ! -----------------------------------------------------------
  ! Subroutine load_runs
  ! -----------------------------------------------------------
  subroutine load_runs(runs)

    use local, only: berry_runs, berry_n_runs, berry_file
    use species_module, only: n_species, species_label
    use input_module, only: leqi
    use GenComms, only: cq_abort, cq_warn

    implicit none

    type(berry_run), allocatable, dimension(:), intent(out) :: runs

    integer :: i, j

    if(berry_n_runs<2) call cq_abort("Berry phase: need at least two runs in Process.PolarisationRuns")
    allocate(runs(berry_n_runs))
    do i = 1, berry_n_runs
       runs(i)%label = berry_runs(i)
       call read_berry_file(runs(i), trim(berry_runs(i))//'/'//trim(berry_file))
       ! Species labels for the output come from this directory's Conquest_input
       if(n_species>0 .and. any(runs(i)%species>n_species)) call cq_abort("Berry phase: species index "// &
            "in "//trim(runs(i)%label)//" exceeds the number of species in Conquest_input ", n_species)
       ! Data files from format 2 on record the species labels; they must match
       if(runs(i)%nsp>0 .and. n_species>0 .and. runs(i)%nsp/=n_species) call cq_abort("Berry phase: "// &
            trim(runs(i)%label)//" records a different number of species than Conquest_input here ", &
            runs(i)%nsp, n_species)
       do j = 1, min(runs(i)%nsp, n_species)
          if(.not.leqi(runs(i)%splabel(j), species_label(j))) call cq_abort("Berry phase: species "// &
               trim(runs(i)%splabel(j))//" in "//trim(runs(i)%label)//" is "//trim(species_label(j))// &
               " in ChemicalSpeciesLabel here")
       end do
       if(i>1) call check_compatible(runs(1), runs(i))
    end do
    ! Species labels: every file that records them against the first such file
    do i = 1, berry_n_runs
       if(runs(i)%nsp>0) exit
    end do
    if(i<=berry_n_runs) then
       do j = i+1, berry_n_runs
          if(runs(j)%nsp==0) cycle
          if(runs(j)%nsp/=runs(i)%nsp) call cq_abort("Berry phase: different species lists in "// &
               trim(runs(i)%label)//" and "//trim(runs(j)%label))
          if(.not.all(leqi_vec(runs(j)%splabel, runs(i)%splabel))) call cq_abort("Berry phase: different "// &
               "species labels in "//trim(runs(i)%label)//" and "//trim(runs(j)%label))
       end do
    end if
    ! Records missing from old data files: compare every file that has them with
    ! the first such file (check_compatible skips pairs lacking one), as on the
    ! release branch (4b03ed8e)
    do i = 1, berry_n_runs
       if(runs(i)%have_shift) exit
    end do
    if(i<=berry_n_runs) then
       do j = i+1, berry_n_runs
          if(runs(j)%have_shift .and. any(abs(runs(j)%shift-runs(i)%shift)>1.0e-8_double)) &
               call cq_abort("Berry phase: different k-point mesh shifts in "//trim(runs(i)%label)// &
               " and "//trim(runs(j)%label))
       end do
    end if
    do i = 1, berry_n_runs
       if(runs(i)%have_nocc) exit
    end do
    if(i<=berry_n_runs) then
       do j = i+1, berry_n_runs
          if(runs(j)%have_nocc) then
             if(any(runs(j)%nocc(1:runs(j)%nspin)/=runs(i)%nocc(1:runs(j)%nspin))) call cq_abort( &
                  "Berry phase: different numbers of occupied bands in "//trim(runs(i)%label)// &
                  " and "//trim(runs(j)%label))
          end if
       end do
    end if
    if(.not.all(runs(:)%have_shift)) call cq_warn("load_runs", "Mesh shift not recorded in some data "// &
         "files (old format): those shifts not compared")
    if(.not.all(runs(:)%have_nocc)) call cq_warn("load_runs", "Occupied bands not recorded in some data "// &
         "files (old format): those band counts not compared")
    return
  end subroutine load_runs

  ! -----------------------------------------------------------
  ! Subroutine check_compatible
  ! -----------------------------------------------------------
  subroutine check_compatible(a, b)

    use GenComms, only: cq_abort

    implicit none

    type(berry_run), intent(in) :: a, b

    integer :: alpha

    if(any(abs(a%lat-b%lat)>1.0e-8_double*maxval(abs(a%lat)))) &
         call cq_abort("Berry phase: different cells in "//trim(a%label)//" and "//trim(b%label))
    if(a%natoms/=b%natoms) call cq_abort("Berry phase: different numbers of atoms in "// &
         trim(a%label)//" and "//trim(b%label))
    if(any(a%species/=b%species)) call cq_abort("Berry phase: different species order in "// &
         trim(a%label)//" and "//trim(b%label))
    if(any(abs(a%zion-b%zion)>1.0e-6_double)) call cq_abort("Berry phase: different ionic charges in "// &
         trim(a%label)//" and "//trim(b%label))
    if(a%nspin/=b%nspin .or. abs(a%spin_factor-b%spin_factor)>1.0e-8_double) call cq_abort( &
         "Berry phase: different spin treatment in "//trim(a%label)//" and "//trim(b%label))
    if(any(a%mesh/=b%mesh)) call cq_abort("Berry phase: different k-point meshes in "// &
         trim(a%label)//" and "//trim(b%label))
    if(a%have_shift .and. b%have_shift) then
       if(any(abs(a%shift-b%shift)>1.0e-8_double)) call cq_abort("Berry phase: different k-point mesh "// &
            "shifts in "//trim(a%label)//" and "//trim(b%label))
    end if
    if(a%have_nocc .and. b%have_nocc) then
       if(any(a%nocc(1:a%nspin)/=b%nocc(1:a%nspin))) call cq_abort( &
            "Berry phase: different numbers of occupied bands in "//trim(a%label)//" and "//trim(b%label))
    end if
    do alpha = 1, 3
       if(a%dir(alpha)%nstr==0 .or. b%dir(alpha)%nstr==0) cycle
       if(a%dir(alpha)%nstr/=b%dir(alpha)%nstr) call cq_abort("Berry phase: different strings in "// &
            trim(a%label)//" and "//trim(b%label), alpha)
       if(any(abs(a%dir(alpha)%kperp-b%dir(alpha)%kperp)>1.0e-6_double)) call cq_abort( &
            "Berry phase: different k-point strings (mesh shift?) in "//trim(a%label)//" and "// &
            trim(b%label), alpha)
    end do
    return
  end subroutine check_compatible

  ! -----------------------------------------------------------
  ! Subroutine delta_pol
  ! -----------------------------------------------------------
  !
  ! Polarisation change from run a to run b (same cell and mesh).  Each
  ! string's phase change is taken on the branch nearest zero, so the result
  ! is exact when every |dphase/2pi| < 1/2 (small displacements).  Returns
  ! the change of the reduced electronic polarisation dred_el(alpha) (units
  ! of e, along a_alpha; valid where have(alpha)) and the Cartesian ionic
  ! change from minimum-image displacements du, so atoms wrapped across the
  ! cell boundary do not add a quantum.  dP_el is the Cartesian electronic
  ! change, valid for the components with ok(i) (see reduced_to_cartesian).
  !
  subroutine delta_pol(a, b, dP_el, dP_ion, du, have, ok, dred_el, max_dx, max_spread)

    use numbers

    implicit none

    type(berry_run), intent(in) :: a, b
    real(double), dimension(3), intent(out) :: dP_el, dP_ion, dred_el
    real(double), dimension(:,:), intent(out) :: du
    logical, dimension(3), intent(out) :: have, ok
    real(double), intent(out) :: max_dx, max_spread

    integer :: alpha, i_spin, i, n
    real(double) :: dx, mean, spread
    real(double), allocatable, dimension(:) :: d

    dP_ion = zero
    do i = 1, a%natoms
       du(:,i) = b%pos(:,i) - a%pos(:,i)
       call min_image(a, du(:,i))
       dP_ion = dP_ion + a%zion(i)*du(:,i)
    end do
    dP_ion = dP_ion/a%volume
    dred_el = zero
    max_dx = zero
    max_spread = zero
    do alpha = 1, 3
       have(alpha) = a%dir(alpha)%nstr>0 .and. b%dir(alpha)%nstr==a%dir(alpha)%nstr
       if(.not.have(alpha)) cycle
       n = a%dir(alpha)%nstr
       allocate(d(n))
       do i_spin = 1, a%nspin
          do i = 1, n
             dx = b%dir(alpha)%x(i,i_spin) - a%dir(alpha)%x(i,i_spin)
             d(i) = dx - anint(dx)
          end do
          mean = sum(d)/real(n,double)
          spread = maxval(abs(d - mean))
          max_dx = max(max_dx, maxval(abs(d)))
          max_spread = max(max_spread, spread)
          dred_el(alpha) = dred_el(alpha) - a%spin_factor*mean
       end do
       deallocate(d)
    end do
    call reduced_to_cartesian(a, dred_el, have, dP_el, ok)
    return
  end subroutine delta_pol

  ! -----------------------------------------------------------
  ! Subroutine process_pol_difference
  ! -----------------------------------------------------------

  !!****f* berry/process_pol_difference *
  !!
  !!  NAME
  !!   process_pol_difference
  !!  PURPOSE
  !!   Polarisation change along the sequence of structures listed in
  !!   Process.PolarisationRuns (first = reference), accumulated step by step
  !!   so that the branch is followed, and the mode effective charge
  !!     Z*_mode,alpha = (Omega/e) dP_alpha / |du|,  |du| = sqrt(sum_k |du_k|^2)
  !!   of the total distortion du.
  !!  AUTHOR
  !!   CONQUEST developers
  !!  CREATION DATE
  !!   2026/11/11
  !!  SOURCE
  !!
  subroutine process_pol_difference

    use numbers
    use units, only: BohrToAng, eVToJ
    use species_module, only: species_label
    use GenComms, only: cq_abort, cq_warn

    implicit none

    type(berry_run), allocatable, dimension(:) :: runs
    integer :: i, n, alpha, natoms
    logical, dimension(3) :: have, ok, have_all, ok_all
    real(double), dimension(3) :: dP_el, dP_ion, P_el, P_ion, P_tot, zmode, dred_el, red_el, red_ion
    real(double), allocatable, dimension(:,:) :: du, du_tot
    real(double) :: max_dx, max_spread, fac_C, norm_u, worst
    character(len=16), dimension(3) :: cval
    character(len=*), parameter :: sub_name = "process_pol_difference"

    call check_serial
    fac_C = eVToJ/(BohrToAng*1.0e-10_double)**2
    call load_runs(runs)
    n = size(runs)
    natoms = runs(1)%natoms
    allocate(du(3,natoms), du_tot(3,natoms))
    write(*,fmt='(/2x,"Polarisation change along ",i4," structures (reference: ",a,")")') n, &
         trim(runs(1)%label)
    P_el = zero
    P_ion = zero
    red_el = zero
    du_tot = zero
    have_all = .true.
    ok_all = .true.
    worst = zero
    write(*,fmt='(/4x,"Step  |du| (bohr)   dP_x            dP_y            dP_z  (e/bohr^2)  max|dphase/2pi|")')
    do i = 2, n
       call delta_pol(runs(i-1), runs(i), dP_el, dP_ion, du, have, ok, dred_el, max_dx, max_spread)
       have_all = have_all .and. have
       ok_all = ok_all .and. ok
       red_el = red_el + dred_el
       P_el = P_el + dP_el
       P_ion = P_ion + dP_ion
       du_tot = du_tot + du
       worst = max(worst, max_dx)
       ! Cartesian components that the Berry directions computed do not give are n/a
       do alpha = 1, 3
          if(ok(alpha)) then
             write(cval(alpha),'(es16.7)') dP_el(alpha) + dP_ion(alpha)
          else
             cval(alpha) = '             n/a'
          end if
       end do
       write(*,fmt='(4x,i4,f12.6,3a16,f12.6,2x,a)') i-1, sqrt(sum(du*du)), cval, max_dx, &
            trim(runs(i)%label)
       if(max_dx>step_warn) call cq_warn(sub_name, "Large Berry-phase change in one step; the "// &
            "branch may be wrong. Add intermediate structures. Step, max|dphase/2pi| ", &
            real(i-1,double), max_dx)
       if(max_spread>string_spread_warn) call cq_warn(sub_name, &
            "Phase changes of strings disagree; increase the k-point mesh. Step, spread ", &
            real(i-1,double), max_spread)
    end do
    P_tot = P_el + P_ion
    norm_u = sqrt(sum(du_tot*du_tot))
    write(*,fmt='(/4x,"Total change (reference -> ",a,")")') trim(runs(n)%label)
    if(.not.axis_aligned(runs(1)%lat)) then
       ! Changes of the reduced polarisation along each lattice vector a_alpha
       red_ion = runs(1)%volume*matmul(runs(1)%lat_inv, P_ion)
       write(*,fmt='(6x,"Reduced change along a_alpha (e): electronic, ionic, total")')
       do alpha = 1, 3
          if(have_all(alpha)) then
             write(*,fmt='(6x,"Lattice direction ",i1,": ",3es16.7)') alpha, red_el(alpha), &
                  red_ion(alpha), red_el(alpha) + red_ion(alpha)
          else
             write(*,fmt='(6x,"Lattice direction ",i1,": no Berry phase data")') alpha
          end if
       end do
       write(*,fmt='(6x,"Cartesian change (x, y, z):")')
    end if
    do alpha = 1, 3
       if(.not.ok_all(alpha)) then
          if(axis_aligned(runs(1)%lat)) then
             write(*,fmt='(6x,"Direction ",i1,": no Berry phase data")') alpha
          else
             write(*,fmt='(6x,"Direction ",i1,": needs Berry phases along all three lattice directions")') alpha
          end if
          cycle
       end if
       write(*,fmt='(6x,"Direction ",i1,": dP_el ",es16.7," dP_ion ",es16.7," dP ",es16.7, &
            &" e/bohr^2 = ",f12.6," uC/cm^2")') alpha, P_el(alpha), P_ion(alpha), P_tot(alpha), &
            P_tot(alpha)*fac_C*100.0_double
    end do
    write(*,fmt='(6x,"|du| = sqrt(sum_k |du_k|^2) = ",f14.8," bohr = ",f14.8," A")') norm_u, &
         norm_u*BohrToAng
    if(norm_u<1.0e-8_double) call cq_abort("Berry phase: the structures are identical (du = 0)")
    zmode = zero
    do alpha = 1, 3
       if(ok_all(alpha)) then
          zmode(alpha) = runs(1)%volume*P_tot(alpha)/norm_u
          write(cval(alpha),'(f16.6)') zmode(alpha)
       else
          cval(alpha) = '             n/a'
       end if
    end do
    write(*,fmt='(/4x,"Mode effective charge Z*_mode = (Omega/e) dP/|du| (e): ",3a16)') cval
    if(all(ok_all)) then
       write(*,fmt='(4x,"Norm of Z*_mode (e): ",f14.6)') sqrt(sum(zmode*zmode))
    else
       write(*,fmt='(4x,"Z*_mode is incomplete (n/a = not given by the Berry directions computed); ",&
            &"norm of the known components only (a lower bound): ",f14.6)') sqrt(sum(zmode*zmode))
    end if
    write(*,fmt='(/4x,"Unit displacement pattern du_k/|du|:")')
    do i = 1, natoms
       write(*,fmt='(6x,i6,2x,a,3f12.7)') i, label_field(species_label(runs(1)%species(i))), du_tot(:,i)/norm_u
    end do
    if(n==2 .and. worst>0.1_double) write(*,fmt='(/4x,"Note: one step with max |dphase/2pi| = ",f8.4, &
         &"; check the branch with intermediate structures")') worst
    write(*,fmt='(/4x,"Note: one collective distortion gives three numbers (dP_x, dP_y, dP_z); it cannot")')
    write(*,fmt='(4x,"determine the 3N x 3 atomic Born effective charges, which need 3N independent")')
    write(*,fmt='(4x,"displacements (Process.Job bec).")')
    deallocate(du, du_tot, runs)
    return
  end subroutine process_pol_difference
  !!***

  ! -----------------------------------------------------------
  ! Subroutine process_bec
  ! -----------------------------------------------------------

  !!****f* berry/process_bec *
  !!
  !!  NAME
  !!   process_bec
  !!  PURPOSE
  !!   Born effective charges Z*_k,ab = (Omega/e) dP_a/du_k,b from runs in
  !!   which one Cartesian coordinate of one atom is displaced from the
  !!   reference (first entry of Process.PolarisationRuns).  The displaced
  !!   atom and direction are found from the coordinates.  For each (k,b) the
  !!   slope is the least-squares fit through the origin of dP against the
  !!   displacement, sum(d dP)/sum(d^2): (dP(+d)-dP(-d))/2d for a +/- pair of
  !!   equal size (central difference), dP/d for a single run (one-sided).
  !!   The quadratic response cancels only when sum(d^3) = 0 (symmetric
  !!   displacements, method C); other two-sided sets are flagged A.  The
  !!   ionic charge is included through dP_ion.  Runs that move more than one
  !!   coordinate are rejected.  Output files of an earlier bec run in this
  !!   directory are deleted first, so that none is left from a failed run.
  !!  AUTHOR
  !!   CONQUEST developers
  !!  CREATION DATE
  !!   2026/11/11
  !!  SOURCE
  !!
  subroutine process_bec

    use numbers
    use local, only: bec_disp_tol, flag_bec_asr
    use species_module, only: species_label
    use GenComms, only: cq_abort, cq_warn

    implicit none

    type(berry_run), allocatable, dimension(:) :: runs
    integer :: i, n, natoms, k, a, b, nmoved, kk, bb, n_skip, n_used
    logical, dimension(3) :: have, ok
    logical :: complete
    logical, allocatable, dimension(:,:) :: plus, minus, sym
    logical :: neutral, apply_asr
    real(double), dimension(3) :: dP_el, dP_ion, dred_el
    real(double), dimension(3,3) :: asr
    real(double), allocatable, dimension(:,:) :: du, sdd, sd3, sa3
    real(double), allocatable, dimension(:,:,:) :: sdp, zstar, zstar_asr
    real(double) :: max_dx, max_spread, delta, net
    character(len=*), parameter :: sub_name = "process_bec"

    call check_serial
    ! Outputs of an earlier run were removed when the input was read
    call load_runs(runs)
    n = size(runs)
    natoms = runs(1)%natoms
    do a = 1, 3
       if(runs(1)%dir(a)%nstr==0) call cq_abort("Berry phase: BEC needs the Berry phase along all "// &
            "three directions (Process.BerryDirection 0) in the reference; missing ", a)
    end do
    allocate(du(3,natoms), sdd(3,natoms), sdp(3,3,natoms), zstar(3,3,natoms), zstar_asr(3,3,natoms), &
         plus(3,natoms), minus(3,natoms), sym(3,natoms), sd3(3,natoms), sa3(3,natoms))
    sdd = zero
    sd3 = zero
    sa3 = zero
    sdp = zero
    plus = .false.
    minus = .false.
    n_skip = 0
    n_used = 0
    write(*,fmt='(/2x,"Born effective charges by finite differences of the Berry-phase polarisation")')
    write(*,fmt='(4x,"Reference: ",a,";  displacement tolerance ",es10.3," bohr")') trim(runs(1)%label), &
         bec_disp_tol
    write(*,fmt='(/4x,"Run                                  atom  dir   delta (bohr)  max|dphase/2pi|")')
    do i = 2, n
       call delta_pol(runs(1), runs(i), dP_el, dP_ion, du, have, ok, dred_el, max_dx, max_spread)
       nmoved = count(abs(du)>bec_disp_tol)
       if(nmoved==0) then
          call cq_warn(sub_name, "Run identical to the reference, skipped: "//trim(runs(i)%label))
          n_skip = n_skip + 1
          cycle
       else if(nmoved>1) then
          write(*,fmt='(/4x,"*** Run ",a," moves ",i6," Cartesian coordinates (several atoms, or one atom ", &
               &"off a Cartesian axis).")') trim(runs(i)%label), nmoved
          write(*,fmt='(4x,"*** Such a displacement gives only three equations (dP_x, dP_y, dP_z)")')
          write(*,fmt='(4x,"*** and cannot determine the 3N x 3 atomic Born effective charges, which need")')
          write(*,fmt='(4x,"*** 3N independent single-atom displacements. Use Process.Job dpo for the mode")')
          write(*,fmt='(4x,"*** effective charge of this distortion. Run skipped.")')
          call cq_warn(sub_name, "Run moving more than one Cartesian coordinate skipped in BEC: "// &
               trim(runs(i)%label), nmoved)
          n_skip = n_skip + 1
          cycle
       end if
       if(.not.all(have) .or. .not.all(ok)) call cq_abort("Berry phase: run lacks Berry phases along "// &
            "all three directions: "//trim(runs(i)%label))
       ! The one displaced coordinate
       do kk = 1, natoms
          do bb = 1, 3
             if(abs(du(bb,kk))>bec_disp_tol) then
                k = kk
                b = bb
             end if
          end do
       end do
       delta = du(b,k)
       write(*,fmt='(4x,a36,i6,i5,es15.6,f12.6)') trim(runs(i)%label), k, b, delta, max_dx
       if(max_dx>step_warn) call cq_warn(sub_name, "Large Berry-phase change for one displacement; "// &
            "use a smaller displacement. Run, max|dphase/2pi|: "//trim(runs(i)%label), max_dx)
       sdd(b,k) = sdd(b,k) + delta*delta
       sd3(b,k) = sd3(b,k) + delta**3
       sa3(b,k) = sa3(b,k) + abs(delta)**3
       sdp(:,b,k) = sdp(:,b,k) + delta*(dP_el + dP_ion)
       if(delta>zero) plus(b,k) = .true.
       if(delta<zero) minus(b,k) = .true.
       n_used = n_used + 1
    end do
    if(n_used==0) call cq_abort("Berry phase: no run in Process.PolarisationRuns displaces one "// &
         "coordinate of one atom from the reference: no Born effective charges. Runs skipped: ", n_skip)
    ! Symmetric sampling (sum d^3 = 0): the quadratic term cancels in the slope
    sym = abs(sd3) <= 1.0e-6_double*sa3
    zstar = zero
    complete = .true.
    do k = 1, natoms
       do b = 1, 3
          if(sdd(b,k)>zero) then
             zstar(:,b,k) = runs(1)%volume*sdp(:,b,k)/sdd(b,k)
          else
             complete = .false.
          end if
       end do
    end do
    write(*,fmt='(/4x,"Used ",i6," displaced runs; skipped ",i6)') n_used, n_skip
    write(*,fmt='(/4x,"Born effective charge tensors Z*_ab = (Omega/e) dP_a/du_b (e);")')
    write(*,fmt='(4x,"rows a = polarisation, columns b = displacement; C = central (symmetric +/-),")')
    write(*,fmt='(4x,"A = two-sided but asymmetric (first order), F = one-sided, - = missing (zero entries)")')
    do k = 1, natoms
       write(*,fmt='(/6x,"Atom ",i6,2x,a,"  Z_ion ",f8.3,"   method (x,y,z): ",3(1x,a1))') k, &
            label_field(species_label(runs(1)%species(k))), runs(1)%zion(k), (method_char(plus(b,k),minus(b,k),sym(b,k)), b=1,3)
       do a = 1, 3
          write(*,fmt='(8x,3f14.6)') zstar(a,:,k)
       end do
       if(all(sdd(:,k)>zero)) then
          write(*,fmt='(8x,"Tr/3 ",f12.6)') (zstar(1,1,k)+zstar(2,2,k)+zstar(3,3,k))/three
       else
          write(*,fmt='(8x,"Tr/3 not available (missing columns)")')
       end if
    end do
    ! Charge neutrality from the recorded ionic charges and occupied bands;
    ! unknown (old data file without NOcc) is not taken as neutral
    neutral = .false.
    net = zero
    if(runs(1)%have_nocc) then
       net = sum(runs(1)%zion) - runs(1)%spin_factor*real(sum(runs(1)%nocc(1:runs(1)%nspin)),double)
       neutral = abs(net) < 1.0e-6_double
    end if
    zstar_asr = zstar
    asr = zero
    if(complete) then
       do a = 1, 3
          do b = 1, 3
             asr(a,b) = sum(zstar(a,b,:))
          end do
       end do
       write(*,fmt='(/4x,"Acoustic sum rule: sum_k Z*_k (should be zero):")')
       do a = 1, 3
          write(*,fmt='(8x,3f14.6)') asr(a,:)
       end do
       write(*,fmt='(4x,"Max |sum_k Z*_k|: ",f12.6,"  (per atom: ",f12.6,")")') maxval(abs(asr)), &
            maxval(abs(asr))/real(natoms,double)
       if(neutral) then
          do k = 1, natoms
             zstar_asr(:,:,k) = zstar(:,:,k) - asr/real(natoms,double)
          end do
       else if(runs(1)%have_nocc) then
          call cq_warn(sub_name, "Charged cell (ionic charge minus electrons): the acoustic sum rule "// &
               "does not apply; no ASR-corrected tensors are written. Net charge ", net)
       else
          call cq_warn(sub_name, "Number of electrons not recorded in the reference data file (old "// &
               "format): neutrality unknown, no ASR-corrected tensors are written")
       end if
       apply_asr = flag_bec_asr .and. neutral
       if(apply_asr) write(*,fmt='(4x,"Process.BECApplyASR T: BEC_extended.xyz holds Z* - (1/N) sum_k Z*_k ", &
            &"(BEC_tensors.json holds both)")')
    else
       call cq_warn(sub_name, "Not all atoms and directions displaced: no acoustic sum rule, "// &
            "no extended XYZ file; missing columns are written as zeros with method -")
    end if
    call write_bec_json(runs(1), zstar, zstar_asr, plus, minus, sym, complete, complete .and. neutral, asr)
    if(complete) then
       if(any(sym .eqv. .false.)) call cq_warn(sub_name, "Not every column is a symmetric central "// &
            "difference (method A or F): the extended XYZ file holds first-order estimates for those")
       call write_bec_xyz(runs(1), merge(zstar_asr, zstar, apply_asr), apply_asr, all(sym))
    end if
    deallocate(du, sdd, sd3, sa3, sdp, zstar, zstar_asr, plus, minus, sym, runs)
    return
  end subroutine process_bec
  !!***

  ! Element-wise case-insensitive comparison of two label lists of equal length
  function leqi_vec(a, b) result(same)

    use input_module, only: leqi

    implicit none

    character(len=*), dimension(:), intent(in) :: a, b
    logical, dimension(size(a)) :: same

    integer :: j

    do j = 1, size(a)
       same(j) = leqi(a(j), b(j))
    end do
  end function leqi_vec

  ! Species label for column output: at least four characters as before, and
  ! the whole label followed by a space when longer (no truncation)
  function label_field(str) result(out)

    implicit none

    character(len=*), intent(in) :: str
    character(len=:), allocatable :: out

    out = str(1:min(len(str),max(4,len_trim(str)+1)))
    if(len(out)<4) out = out//repeat(' ',4-len(out))
    return
  end function label_field

  character(len=1) function method_char(plus, minus, sym)

    implicit none

    logical, intent(in) :: plus, minus, sym

    if(plus .and. minus .and. sym) then
       method_char = 'C'
    else if(plus .and. minus) then
       method_char = 'A'
    else if(plus .or. minus) then
       method_char = 'F'
    else
       method_char = '-'
    end if
  end function method_char

  ! -----------------------------------------------------------
  ! Subroutine write_bec_xyz
  ! -----------------------------------------------------------
  !
  ! Extended XYZ in the layout of SevenNet-Polar BEC datasets:
  ! species, positions (A), born_effective_charges (9, row-major Z[pol,disp])
  !
  subroutine write_bec_xyz(ref, zstar, asr_applied, all_central)

    use numbers
    use units, only: BohrToAng
    use species_module, only: species_label
    use input_module, only: io_assign, io_close

    implicit none

    type(berry_run), intent(in) :: ref
    real(double), dimension(:,:,:), intent(in) :: zstar
    logical, intent(in) :: asr_applied, all_central

    integer :: lun, k, a
    character(len=1) :: tf
    character(len=7) :: fd

    tf = 'F'
    if(asr_applied) tf = 'T'
    ! Finite-difference method of the whole set (per column: BEC_tensors.json)
    fd = 'mixed'
    if(all_central) fd = 'central'
    call io_assign(lun)
    open(unit=lun, file='BEC_extended.xyz', status='replace')
    write(lun,'(i8)') ref%natoms
    write(lun,'(a,9f16.8,a,a,a)') 'Lattice="', ref%lat*BohrToAng, &
         '" Properties=species:S:1:pos:R:3:born_effective_charges:R:9 '// &
         'bec_tensor_convention="Z[polarization_cartesian,displacement_cartesian]" asr_corrected=', tf, &
         ' bec_finite_difference='//trim(fd)//' pbc="T T T"'
    do k = 1, ref%natoms
       write(lun,'(a,3f16.8,9f14.8)') label_field(species_label(ref%species(k))), ref%pos(:,k)*BohrToAng, &
            ((zstar(a,1:3,k)), a=1,3)
    end do
    call io_close(lun)
    write(*,fmt='(4x,"Written BEC_extended.xyz")')
    return
  end subroutine write_bec_xyz

  ! -----------------------------------------------------------
  ! Subroutine write_bec_json
  ! -----------------------------------------------------------
  subroutine write_bec_json(ref, zstar, zstar_asr, plus, minus, sym, complete, has_asr, asr)

    use numbers
    use units, only: BohrToAng
    use species_module, only: species_label
    use input_module, only: io_assign, io_close

    implicit none

    type(berry_run), intent(in) :: ref
    real(double), dimension(:,:,:), intent(in) :: zstar, zstar_asr
    logical, dimension(:,:), intent(in) :: plus, minus, sym
    logical, intent(in) :: complete, has_asr
    real(double), dimension(3,3), intent(in) :: asr

    integer :: lun, k, a
    character(len=2) :: sep

    call io_assign(lun)
    open(unit=lun, file='BEC_tensors.json', status='replace')
    write(lun,'(a)') '{'
    write(lun,'(a)') '  "format": "CONQUEST PostProcessCQ BEC 1",'
    write(lun,'(a)') '  "units": {"lattice": "angstrom", "positions": "angstrom", "born_effective_charges": "e"},'
    write(lun,'(a)') '  "bec_tensor_convention": "Z[polarization_cartesian,displacement_cartesian]",'
    write(lun,'(a,a,a)') '  "reference": "', json_string(trim(ref%label)), '",'
    if(complete) then
       write(lun,'(a)') '  "complete": true,'
    else
       write(lun,'(a)') '  "complete": false,'
    end if
    ! Rows a_1, a_2, a_3 (Cartesian)
    write(lun,'(a,3(a,f16.8,a,f16.8,a,f16.8,a))') '  "lattice": [', &
         ('[', ref%lat(1,a)*BohrToAng, ', ', ref%lat(2,a)*BohrToAng, ', ', ref%lat(3,a)*BohrToAng, &
         merge('], ', ']],', a<3), a=1,3)
    write(lun,'(a)') '  "atoms": ['
    do k = 1, ref%natoms
       sep = ', '
       if(k==ref%natoms) sep = '  '
       write(lun,'(a,a,a,f10.4,a,3(f16.8,a))') '    {"species": "', json_string(trim(species_label(ref%species(k)))), &
            '", "z_ion": ', ref%zion(k), ', "position": [', ref%pos(1,k)*BohrToAng, ', ', &
            ref%pos(2,k)*BohrToAng, ', ', ref%pos(3,k)*BohrToAng, '],'
       write(lun,'(a,3(a,a,a))') '     "method": [', ('"',method_char(plus(a,k),minus(a,k),sym(a,k)),'", ', &
            a=1,2), '"', method_char(plus(3,k),minus(3,k),sym(3,k)), '"],'
       write(lun,'(a)', advance='no') '     "born_effective_charges": '
       call write_json_matrix(lun, zstar(:,:,k))
       if(has_asr) then
          write(lun,'(a)') ','
          write(lun,'(a)', advance='no') '     "born_effective_charges_asr": '
          call write_json_matrix(lun, zstar_asr(:,:,k))
       end if
       write(lun,'(a)') '}'//trim(sep)
    end do
    write(lun,'(a)', advance='no') '  ]'
    if(has_asr) then
       write(lun,'(a)') ','
       write(lun,'(a)', advance='no') '  "asr_sum": '
       call write_json_matrix(lun, asr)
    end if
    write(lun,'(/a)') '}'
    call io_close(lun)
    write(*,fmt='(4x,"Written BEC_tensors.json")')
    return
  end subroutine write_bec_json

  ! -----------------------------------------------------------
  ! Subroutine check_serial
  ! -----------------------------------------------------------
  !
  ! The Berry-phase jobs are serial: every process would write the same files
  !
  subroutine check_serial

    use GenComms, only: numprocs, cq_abort

    implicit none

    if(numprocs>1) call cq_abort("Berry phase: Process.Job pol, dpo and bec run on one MPI "// &
         "process; run one PostProcessCQ per structure. Processes: ", numprocs)
    return
  end subroutine check_serial

  ! -----------------------------------------------------------
  ! Function json_string
  ! -----------------------------------------------------------
  !
  ! JSON string body: quotation marks, backslashes and control characters
  ! escaped
  !
  function json_string(str) result(out)

    implicit none

    character(len=*), intent(in) :: str
    character(len=:), allocatable :: out

    integer :: i, c
    character(len=5) :: u

    out = ''
    do i = 1, len(str)
       c = iachar(str(i:i))
       if(str(i:i)=='"' .or. c==92) then
          out = out//achar(92)//str(i:i)
       else if(c<32 .or. c==127) then
          write(u,'("u",z4.4)') c
          out = out//achar(92)//u(1:5)
       else
          out = out//str(i:i)
       end if
    end do
    return
  end function json_string


  subroutine write_json_matrix(lun, z)

    implicit none

    integer, intent(in) :: lun
    real(double), dimension(3,3), intent(in) :: z

    write(lun,'(a,3(a,f14.8,a,f14.8,a,f14.8,a))', advance='no') '[', &
         '[', z(1,1), ', ', z(1,2), ', ', z(1,3), '], ', &
         '[', z(2,1), ', ', z(2,2), ', ', z(2,3), '], ', &
         '[', z(3,1), ', ', z(3,2), ', ', z(3,3), ']]'
    return
  end subroutine write_json_matrix

end module berry
