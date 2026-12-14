module local

  use datatypes

  ! These give the number of blocks in x, y and z
  integer :: nblockx, nblocky, nblockz
  real(double) :: block_size_x, block_size_y, block_size_z, grid_x, grid_y, grid_z

  ! Processes used
  integer :: nprocs

  integer :: nkp, n_eval_window, n_bands_active, n_bands_total, n_bands_process
  integer, dimension(:), allocatable :: band_no, active_bands, band_proc_no, band_full_to_active
  real(double), dimension(2) :: efermi ! Allow two Fermi levels with spin
  real(double), dimension(:), allocatable :: kx,ky,kz, wtk
  real(double), dimension(:,:,:), allocatable :: eigenvalues
  ! Occupations in eigenvalues.dat, per spin (Berry-phase jobs only)
  real(double), dimension(:,:,:), allocatable :: occupations
  real(double), parameter :: occ_missing = -1000.0_double ! not in the file
  integer, dimension(:,:,:), allocatable :: band_active_kp
  integer, dimension(:,:), allocatable   :: band_active_all
  real(double), dimension(:,:,:), allocatable :: current
  ! pDOS rotation
  logical :: flag_rotate_pdos, flag_rotate_pdos_debug
  integer :: flag_rotate_pdos_mode, rotate_pdos_natoms
  character(len=5) :: flag_rotate_pdos_units
  real(double), dimension(:,:,:), allocatable :: U1, U2 ! Rotation matrices
  real(double) :: pdos_ax(3), pdos_ay(3), pdos_az(3) ! axes to rotate pDOS into
  real(double), dimension(:,:), allocatable :: euler_angles ! Euler angles to rotate pDOS by
  real(double), dimension(:,:), allocatable :: axes_angles ! Axis angles to rotate pDOS by
  integer, dimension(:), allocatable :: rotate_pdos_atoms ! Array of atoms to rotate (mode 1 or 3)
  integer, dimension(:,:), allocatable :: find_neighbours ! mode 2
  integer, dimension(:), allocatable :: nghbr_arr ! holds nearest neighbour atoms


  ! Store eigenvector coefficients
  complex(double_cplx), allocatable, dimension(:,:,:,:,:), save :: evec_coeff ! PAOs, atoms, bands, kpoints, spin
  complex(double_cplx), dimension(:,:,:,:,:), allocatable :: scaled_evec_coeff


  character(len=50) :: root_file

  real(double) :: stm_bias, fermi_offset, stm_z_min, stm_z_max, stm_x_min, stm_x_max, &
       stm_y_min, stm_y_max, stm_broad, gpv, E_wf_min, E_wf_max, E_procwf_min, E_procwf_max
  integer :: nptsx, nptsy, nptsz, nxmin, nymin, nzmin
  integer :: nrptx, nrpty, nrptz, nsampx, nsampy, nsampz

  integer :: flag_output
  integer, parameter :: dx = 1
  integer, parameter :: cube = 2

  integer :: flag_proc_band_str
  logical :: flag_only_charge, flag_by_kpoint, flag_wf_range, flag_proc_range, flag_procwf_range_Ef
  logical :: flag_total_iDOS, flag_write_forces, flag_write_spin_moments, flag_l_resolved, flag_lm_resolved
  logical :: flag_outputWF_real
  character(len=80) :: charge_stub

  integer :: i_job ! Job type
  integer :: coord_format ! Output format: xyz (1) or cell (2)

  type block_set
     integer :: process, num_blocks
     integer, pointer, dimension(:) :: num, nx, ny, nz, active
  end type block_set

  type(block_set), allocatable, dimension(:) :: block_store

  ! From DiagModule
  real(double) :: kT
  ! Flags controlling Methfessel-Paxton approximation to step-function
  integer :: flag_smear_type, iMethfessel_Paxton
  integer :: n_atoms_pDOS
  integer, dimension(:), allocatable :: pDOS_atom_index
  logical :: flag_expand_range

  ! Berry-phase polarisation and Born effective charges (berry_module)
  integer, dimension(3) :: berry_mp              ! Monkhorst-Pack mesh of the run
  real(double), dimension(3) :: berry_mp_shift   ! and its shift (fractional)
  integer :: berry_direction                     ! 0 = all, 1-3 = x, y, z
  integer, dimension(2) :: berry_nocc_in         ! occupied bands per spin (0 = from Ef)
  real(double) :: berry_net_charge               ! General.NetCharge
  character(len=80) :: berry_file                ! data file for one structure
  real(double) :: berry_table_mb                 ! memory limit for PAO tables (MB)
  real(double) :: berry_max_mem_mb               ! abort above this estimated memory (MB; 0 = no check)
  character(len=8) :: berry_overlap              ! grid | matrix | expand | analytic (overlaps between k-points)
  real(double) :: berry_ortho_tol                ! largest |C^H S C - 1| of the occupied bands accepted
  logical :: flag_berry_check_matrices           ! analytic: also integrate S, X on the grid and compare
  integer :: berry_n_runs                        ! directories in Process.PolarisationRuns
  character(len=256), dimension(:), allocatable :: berry_runs
  real(double) :: bec_disp_tol                   ! smallest displacement recognised (bohr)
  logical :: flag_bec_asr                        ! apply ASR correction to output files
  ! Displaced runs for the Born effective charges (displace_module)
  real(double) :: bec_delta                      ! displacement (bohr)
  character(len=80) :: bec_directory             ! directory to create
  character(len=80) :: bec_coord_file            ! IO.Coordinates
  logical :: flag_bec_one_sided                  ! only +delta
  integer, dimension(:), allocatable :: bec_atoms ! atoms to move (not allocated: all)
end module local
