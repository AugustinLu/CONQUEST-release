! Utilities associated with reading input for Conquest charge/STM manipulation
module read

  implicit none

  character(len=80) :: block_file

contains

  ! Read Conquest_input file for parameters from simulation, output parameters and coordinates
  subroutine read_input

    use global_module, ONLY: flag_assign_blocks, flag_fractional_atomic_coords, nspin, &
         flag_wf_range_Ef, E_DOS_min, E_DOS_max, sigma_DOS, n_DOS, ni_in_cell, flag_fix_spin_population
    use local
    use input_module
    use numbers
    use io_module, ONLY: pdb_format, pdb_template, read_atomic_positions, flag_MatrixFile_BinaryFormat
    use dimens, ONLY: r_super_x, r_super_y, r_super_z, GridCutoff
    use species_module, ONLY: n_species, species_label, species_file, mass, type_species, charge, nsf_species,&
         species_from_files
    use units, ONLY: HaToeV, dist_units, dist_conv, ang, bohr, BohrToAng
    use block_module, only: n_pts_in_block, in_block_x,in_block_y,in_block_z, blocks_raster, blocks_hilbert
    use pseudo_tm_info, only: setup_pseudo_info
    use GenComms,       only: cq_abort
    use pseudopotential_common, only: pseudo_type, ABINIT, OLDPS, SIESTA

    implicit none

    character(len=80) :: input_string, proc_coords, tmp
    integer :: i, j, n_grid_x, n_grid_y, n_grid_z
    integer :: n_kp_lines
    logical :: flag_kp_lines, flag_spin_polarisation, flag_Multisite
    real(double) :: dk
    character(len=5) :: ps_type !To find which pseudo we use
    character(len=3) :: job

    ! Load the Conquest_input files
    call load_input
    ! Remove outputs of an earlier Berry-phase job before anything can fail
    call clear_berry_outputs
    ! Now scan for parameters
    ! Distance units
    tmp = fdf_string(8,'General.DistanceUnits','bohr')
    if(leqi(tmp(1:2),'a0').OR.leqi(tmp(1:2),'bo')) then
       dist_units = bohr
       dist_conv = one
    else if(leqi(tmp(1:1),'A')) then
       dist_units = ang
       ! NB this is used to convert internal Conquest distances in Bohr to Angstroms for output
       dist_conv = BohrToAng
    endif
    ! Spin
    flag_spin_polarisation   = fdf_boolean('Spin.SpinPolarised', .false.)
    nspin = 1
    if(flag_spin_polarisation) nspin = 2
    flag_fix_spin_population = fdf_boolean('Spin.FixSpin',.false.)
    ! Grid spacing
    n_grid_x   = fdf_integer('Grid.PointsAlongX',0)
    n_grid_y   = fdf_integer('Grid.PointsAlongY',0)
    n_grid_z   = fdf_integer('Grid.PointsAlongZ',0)
    if(n_grid_x>0.AND.n_grid_y>0.AND.n_grid_z>0) then
       dk = pi/min(n_grid_x, n_grid_y, n_grid_z)
       GridCutoff = half*dk*dk
    else
       GridCutoff = fdf_double('Grid.GridCutoff',50.0_double)
    end if
    ! Block size in grid points
    in_block_x = fdf_integer('Grid.InBlockX',4)
    in_block_y = fdf_integer('Grid.InBlockY',4)
    in_block_z = fdf_integer('Grid.InBlockZ',4)
    n_pts_in_block = in_block_x*in_block_y*in_block_z
    ! Distribution of grid points
    input_string = fdf_string(10,'General.BlockAssign','Hilbert')
    if(leqi(input_string,'Raster')) then
       flag_assign_blocks = blocks_raster
       block_file = 'raster_make_blk.dat'
    else if(leqi(input_string,'Hilbert')) then
       flag_assign_blocks = blocks_hilbert
       block_file = 'hilbert_make_blk.dat'
    end if
    ! If we don't read blocks, we'll need to have a rastering routine
    !flag_read_blocks = fdf_boolean('Grid.ReadBlocksCharge',.false.)
    ! Atomic coordinates - file, format etc
    flag_fractional_atomic_coords = &
         fdf_boolean('IO.FractionalAtomicCoords',.true.)
    input_string = fdf_string(80,'IO.Coordinates',' ')
    proc_coords = fdf_string(80,'Process.Coordinates',input_string)
    pdb_format = fdf_boolean ('IO.PdbIn',.false.)
    if ( pdb_format ) then
       pdb_template = fdf_string(80,'IO.PdbTemplate',proc_coords)
    else
       pdb_template = fdf_string(80,'IO.PdbTemplate',' ')
    end if
    ! Format of wavefunction coefficient files
    flag_MatrixFile_BinaryFormat = fdf_boolean('IO.MatrixFile.BinaryFormat', .true.)
    ! Number of species
    n_species = fdf_integer('General.NumberOfSpecies',1)
    ! And read the positions
    call read_atomic_positions(trim(proc_coords))
    flag_Multisite = fdf_boolean('Basis.MultisiteSF', .false.)
    ! Find job to perform
    job = fdf_string(3,'Process.Job','pos') ! Default to converting output
    if(leqi(job,'pos').or.leqi(job,'coo')) then
       i_job = 1
       ! Allow user to specify output filename
       root_file = fdf_string(50,'Process.RootFile',trim(proc_coords))
       input_string = fdf_string(3,'Process.CoordFormat','xyz')
       if(leqi(input_string,'xyz')) then
          coord_format=1
       else if(leqi(input_string,'cel')) then
          coord_format=2
       else if(leqi(input_string,'xsf')) then
          coord_format=3
          flag_write_forces = fdf_boolean('Process.WriteForces',.false.)
          flag_write_spin_moments = fdf_boolean('Process.WriteSpinMoments',.false.)
          if(flag_write_forces .and. flag_write_spin_moments) call cq_abort("Cannot have both forces and spin moments output")
       else
          call cq_abort("Unrecognised output format: "//trim(input_string))
       end if
    else if(leqi(job,'chg').or.leqi(job,'cha').or.leqi(job,'den')) then
       i_job = 2
    else if(leqi(job,'ban')) then
       i_job = 3
    else if(leqi(job,'ter').or.leqi(job,'th')) then
       i_job = 4
       ! Allow user to specify output filename
       root_file = fdf_string(50,'Process.RootFile','STM')
    else if(leqi(job,'stm')) then
       i_job = 5
       ! Allow user to specify output filename
       root_file = fdf_string(50,'Process.RootFile','STM')
    else if(leqi(job,'dos')) then
       i_job = 6
    else if(leqi(job,'pdo').or.leqi(job,'pro')) then
       i_job = 7
    else if(leqi(job,'str').or.leqi(job,'bst')) then
       i_job = 8
       ! x-axis for band structure plots
       input_string = fdf_string(1,'Process.BandStrucAxis','n')
       if(leqi(input_string,'n')) then      ! K-point number
          flag_proc_band_str = 4
       else if(leqi(input_string,'a')) then ! All k-points
          flag_proc_band_str = 0
       else if(leqi(input_string,'x')) then ! kx
          flag_proc_band_str = 1
       else if(leqi(input_string,'y')) then ! ky
          flag_proc_band_str = 2
       else if(leqi(input_string,'z')) then ! kz
          flag_proc_band_str = 3
       else                                 ! All k-points
          flag_proc_band_str = 4
       end if
    else if(leqi(job,'pol').or.leqi(job,'ber')) then
       i_job = 9  ! Berry-phase polarisation of one structure
    else if(leqi(job,'dpo')) then
       i_job = 10 ! Polarisation change and mode effective charge
    else if(leqi(job,'bec')) then
       i_job = 11 ! Born effective charges by finite differences
    else if(leqi(job,'dis')) then
       i_job = 12 ! Create the displaced runs for job bec
    end if
    !
    charge_stub = fdf_string(80,'Process.ChargeStub','chden')
    ! STM parameters
    ! NB Bias will be in volts
    stm_bias = fdf_double('STM.BiasVoltage',zero)
    ! Allow for Fermi level offset, also in volts
    fermi_offset = fdf_double('STM.FermiOffset',zero)
    ! Restrict the area that we consider
    stm_x_min = zero
    stm_y_min = zero
    stm_x_max = r_super_x
    stm_y_max = r_super_y
    if(i_job==4.or.i_job==5) then
       stm_z_min = fdf_double('Process.MinZ',zero)
       stm_z_max = fdf_double('Process.MaxZ',r_super_z)
    else
       stm_z_min = zero
       stm_z_max = r_super_z
    end if
    !stm_x_min = fdf_double('Process.MinX',zero)
    !stm_x_max = fdf_double('Process.MaxX',r_super_x)
    !stm_y_min = fdf_double('Process.MinY',zero)
    !stm_y_max = fdf_double('Process.MaxY',r_super_y)
    ! Broadening of the energy levels - in Ha
    stm_broad = fdf_double('STM.Sigma',0.001_double)
    stm_broad = stm_broad*HaToeV
    ! Read number of k-points for consistency
    nkp = fdf_integer('Diag.NumKpts',1)
    flag_kp_lines = fdf_boolean('Diag.KspaceLines',.false.)
    if(flag_kp_lines) then
       n_kp_lines = fdf_integer('Diag.NumKptLines',1)
       nkp = nkp*n_kp_lines
    end if
    ! Smearing parameters from Conquest
    kT = fdf_double('Diag.kT',0.001_double)
    ! Method to approximate step function for occupation number
    flag_smear_type = fdf_integer('Diag.SmearingType',0)
    iMethfessel_Paxton = fdf_integer('Diag.MPOrder',0)
    ! Repeat the cell
    nrptx = fdf_integer('Process.RepeatX',1)
    nrpty = fdf_integer('Process.RepeatY',1)
    nrptz = fdf_integer('Process.RepeatZ',1)
    nsampx = fdf_integer('Process.SampleX',1)
    nsampy = fdf_integer('Process.SampleY',1)
    nsampz = fdf_integer('Process.SampleZ',1)
    ! Energy limits (relative to Ef or absolute)
    E_wf_min = fdf_double('IO.min_wf_E',zero)
    E_wf_max = fdf_double('IO.max_wf_E',zero)
    if(i_job==9) call read_wf_output_spec ! Bands written out by Conquest
    if(i_job>=9 .and. i_job<=12) call read_berry_input
    if(i_job==3 .or. i_job==4 .or. i_job==5 .or. i_job==8) then ! Band-resolved charge or STM
       ! Read in details of bands output from Conquest
       call read_wf_output_spec
       ! Now read details of bands to output from processing
       ! Energy limits
       E_procwf_min = fdf_double('Process.min_wf_E',E_wf_min)
       E_procwf_max = fdf_double('Process.max_wf_E',E_wf_max)
       ! Is the range relative to Ef (T) or absolute (F)
       flag_procwf_range_Ef = fdf_boolean('Process.WFRangeRelative',flag_wf_range_Ef)
       n_bands_process = fdf_integer('Process.noWF',0)
       if(n_bands_process>0) then
          allocate(band_proc_no(n_bands_process))
          if (fdf_block('WaveFunctionsProcess')) then
             if(1+block_end-block_start<n_bands_process) then
                write(*,*) "Too few wf no in WaveFunctionsOut: ",1+block_end-block_start,n_bands_process
                stop
             end if
             do i=1,n_bands_process
                read(unit=input_array(block_start+i-1),fmt=*) band_proc_no(i)
             end do
             call fdf_endblock
          end if
          flag_proc_range = .false.
       else
          if(abs(E_procwf_max-E_procwf_min)>1e-8_double) then
             flag_proc_range = .true.
          else
             call cq_abort("Need either a range or a number of bands")
          end if
       end if
    end if ! i_job == 3 or 4 or 5
    ! Output format
    ps_type = fdf_string(4,'Process.OutputFormat','cube')
    if(leqi(ps_type,'cube')) then
       flag_output = cube
    !else if(leqi(ps_type,'dx')) then
    !   flag_output = dx
    else
       write(*,*) "Output format ",ps_type," not recognised.  Only cube available at present."
       stop
    end if
    flag_by_kpoint = fdf_boolean('Process.outputWF_by_kpoint',.false.)
    ! if output only the real part of WFs (for Gamma-point only)
    flag_outputWF_real = .false.
    if (leqi(job,'ban')) flag_outputWF_real = fdf_boolean('Process.outputWF_real',.false.)
    ! DOS
    flag_wf_range_Ef = fdf_boolean('IO.WFRangeRelative',.true.)
    flag_procwf_range_Ef = fdf_boolean('Process.WFRangeRelative',flag_wf_range_Ef)
    if(i_job==6.or.i_job==7.or.i_job==8) then
       ! Add flag for window relative to Fermi level
       E_DOS_min = fdf_double('Process.min_DOS_E',E_wf_min)
       E_DOS_max = fdf_double('Process.max_DOS_E',E_wf_max)
       ! ExpandRange allows for the broadening of peaks in energy range
       ! If user did not set limits, default to expanding range
       if(((abs(E_DOS_min-E_wf_min)>1e-8_double).or.(abs(E_DOS_max-E_wf_max)>1e-8_double)).or. &
            (abs(E_wf_min)>1e-8_double.or.abs(E_wf_max)>1e-8_double)) then ! At least one set
          flag_expand_range = fdf_boolean('Process.ExpandRange',.false.)
          flag_wf_range_Ef = fdf_boolean('IO.WFRangeRelative',.true.)
          flag_procwf_range_Ef = fdf_boolean('Process.WFRangeRelative',flag_wf_range_Ef)
       else ! Defaults used
          flag_expand_range = fdf_boolean('Process.ExpandRange',.true.)
          ! If the limits are set automatically then don't treat limits as relative
          flag_wf_range_Ef = fdf_boolean('IO.WFRangeRelative',.false.)
          flag_procwf_range_Ef = fdf_boolean('Process.WFRangeRelative',flag_wf_range_Ef)
       end if
       sigma_DOS = fdf_double('Process.sigma_DOS',0.001_double) ! Better than adaptive
       n_DOS = fdf_integer('Process.n_DOS',1001)
       flag_total_iDOS = fdf_boolean('Process.TotalIntegratedDOS',.false.)
    end if
    if(i_job==7) then
       ! If no limits specified, cover whole range
       if(abs(E_wf_max-E_wf_min)<1e-8_double) then
          E_wf_min = -BIG
          E_wf_max =  BIG
       end if
       flag_wf_range = .true.
       flag_l_resolved = fdf_boolean('Process.pDOS_l_resolved',.false.)
       flag_lm_resolved = fdf_boolean('Process.pDOS_lm_resolved',.false.)
       if(flag_lm_resolved .and. (.not.flag_l_resolved)) flag_l_resolved = .true.
       ! How many atoms?
       n_atoms_pDOS = fdf_integer('Process.n_atoms_pDOS',0)
       if(n_atoms_pDOS==0) then ! All atoms
          n_atoms_pDOS = ni_in_cell
          allocate(pDOS_atom_index(n_atoms_pDOS))
          do i=1,ni_in_cell
             pDOS_atom_index(i)=i
          end do
       else
          allocate(pDOS_atom_index(n_atoms_pDOS))
          if(fdf_block('pDOS_atoms')) then
             if(1+block_end-block_start<n_atoms_pDOS) &
                  call cq_abort("Too few atoms in pDOS_atoms: ",&
                  1+block_end-block_start,n_atoms_pDOS)
             do i=1,n_atoms_pDOS
                read(unit=input_array(block_start+i-1),fmt=*) pDOS_atom_index(i)
             end do
             call fdf_endblock
          else
             call cq_abort("Specified n_atoms_pDOS but no pDOS_atoms block")
          end if
       end if
       ! Define pDOS rotation input
       flag_rotate_pdos = fdf_boolean('Process.RotatePDOS',.false.)
       flag_rotate_pdos_debug = fdf_boolean('Process.RotatePDOSDebug',.false.)
       flag_rotate_pdos_mode = fdf_integer('Process.RotatePDOSMode',0)
       rotate_pdos_natoms = fdf_integer('Process.RotatePDOS.NumAtoms',1)
       flag_rotate_pdos_units = fdf_string(7, 'Process.RotatePDOSAngle',"deg") ! deg or rad
       if (flag_rotate_pDOS) then
          if(fdf_block('pDOSAxes') .and. flag_rotate_pdos_mode == 0) then
             if(1+block_end-block_start<3) &
                  call cq_abort("Too few vectors in pDOS_axes: ",&
                  1+block_end-block_start,3)
             ! Expect exactly 3 vectors -> 3 reads
             read (unit=input_array(block_start),fmt=*) pdos_ax
             read (unit=input_array(block_start+1),fmt=*) pdos_ay
             read (unit=input_array(block_start+2),fmt=*) pdos_az
             call fdf_endblock
          else if (fdf_block('pDOSEuler') .and. flag_rotate_pdos_mode == 1) then
             if(1+block_end-block_start<rotate_pdos_natoms) &
                  call cq_abort("Too few atoms provided in pDOSEuler block: ",&
                  1+block_end-block_start,rotate_pdos_natoms)
             ! In each line, expect an integer followed by 3 floats
             allocate(euler_angles(3, rotate_pdos_natoms))
             allocate(rotate_pdos_atoms(rotate_pdos_natoms))
             do i = 1, rotate_pdos_natoms
                read (unit=input_array(block_start+i-1),fmt=*) rotate_pdos_atoms(i), euler_angles(:,i)
             end do
             if (flag_rotate_pdos_units == "deg") then
                euler_angles = euler_angles * (pi / 180.0_double)
             end if
             call fdf_endblock
          else if(fdf_block('pDOSNeighbours') .and. flag_rotate_pdos_mode == 2) then
             if (rotate_pdos_natoms  .lt. 1) &
                  call cq_abort("Atoms to rotate about was not at least 1")
             allocate(find_neighbours(4, rotate_pdos_natoms))
             do i=1,rotate_pdos_natoms
                read (unit=input_array(block_start+i-1),fmt=*) &
                     find_neighbours(1,i), find_neighbours(2,i), find_neighbours(3,i), &
                     find_neighbours(4,i)
                if (find_neighbours(2,i) < 0 .or. find_neighbours(2,i) > 2) &
                     call cq_abort("Local geometry flag in block pDOSNeighbours was not 0 or 1: ",&
                     1+block_end-block_start,2)
                if (find_neighbours(3,i) < -1 .or. find_neighbours(3,i) > ni_in_cell) &
                     call cq_abort("Input for principal axis must be -1 (shortest bond), 0 (longest bond) or neighbour in cell",&
                     1+block_end-block_start,3)
                if (find_neighbours(4,i) < 0 .or. find_neighbours(4,i) > ni_in_cell) &
                     call cq_abort("Input for second axis must be 0 or neighbour in cell",&
                     1+block_end-block_start,4)
             end do
             call fdf_endblock
          else if (fdf_block('pDOSAxisAngle') .and. flag_rotate_pdos_mode == 3) then
             if(1+block_end-block_start<rotate_pdos_natoms) &
                  call cq_abort("Too few atoms provided in pDOSAxisAngle block: ",&
                  1+block_end-block_start,rotate_pdos_natoms)
             ! In each line, expect an integer followed by 4 floats
             allocate(axes_angles(4, rotate_pdos_natoms))
             allocate(rotate_pdos_atoms(rotate_pdos_natoms))
             do i = 1, rotate_pdos_natoms
                read (unit=input_array(block_start+i-1),fmt=*) rotate_pdos_atoms(i), axes_angles(:,i)
                axes_angles(1:3,i) = axes_angles(1:3,i)  / norm2(axes_angles(1:3,i))
             end do
             if (flag_rotate_pdos_units == "deg") then
                axes_angles(4,:) = axes_angles(4,:) * (pi / 180.0_double)
             end if
             call fdf_endblock
          else
             call cq_abort("Unknown rotation input: ", flag_rotate_pdos_mode)
          end if ! pDOS mode
       end if ! if rotate PDOS
    end if ! i_job 7
    ! Now read PS files for atomic information
    call allocate_species_vars
    ps_type = fdf_string(5,'General.PseudopotentialType','haman')
    if(leqi(ps_type,'siest')) then
       pseudo_type = SIESTA
    else if(leqi(ps_type,'plato').OR.leqi(ps_type,'haman')) then
       pseudo_type = ABINIT
    else
       pseudo_type = OLDPS
    endif
    species_from_files = fdf_boolean('General.PAOFromFiles',.false.)
    if(fdf_block('ChemicalSpeciesLabel')) then
       if(1+block_end-block_start<n_species) &
            call cq_abort("Too few species in ChemicalSpeciesLabel: ",&
            1+block_end-block_start,n_species)
       do i=1,n_species
          ! **<lat>** Added the optional filename
          if ( species_from_files ) then
             read (unit=input_array(block_start+i-1),fmt=*) &
                  j, mass(j),       &
                  species_label(j), &
                  species_file(j)
          else
             read (unit=input_array(block_start+i-1),fmt=*) &
                  j, mass(j),       &
                  species_label(j)
          end if
          type_species(j)=j
       end do
       call fdf_endblock
    end if
    do i=1,n_species
       if(fdf_block(species_label(i))) then
          charge(i)        = fdf_double ('Atom.ValenceCharge',zero)
          nsf_species(i)   = fdf_integer('Atom.NumberOfSupports',0)
          call fdf_endblock
       end if
    end do
    call setup_pseudo_info ! Get atomic number of species
    call io_close(fdf_out)
    return
  end subroutine read_input

  ! Which bands Conquest wrote to Process*WF.dat: a list (IO.maxnoWF and
  ! WaveFunctionsOut) or an energy window (IO.min_wf_E, IO.max_wf_E)
  subroutine read_wf_output_spec

    use datatypes
    use numbers, only: BIG
    use global_module, only: flag_wf_range_Ef
    use local, only: n_bands_active, band_no, flag_wf_range, E_wf_min, E_wf_max
    use input_module
    use GenComms, only: cq_abort

    implicit none

    integer :: i

    n_bands_active=fdf_integer('IO.maxnoWF',0)
    if(n_bands_active<0) call cq_abort("IO.maxnoWF must not be negative: ",n_bands_active)
    if(n_bands_active>0) then
       allocate(band_no(n_bands_active))
       if (fdf_block('WaveFunctionsOut')) then
          if(1+block_end-block_start<n_bands_active) then
             call cq_abort("Too few wf no in WaveFunctionsOut: ",1+block_end-block_start,n_bands_active)
          end if
          do i=1,n_bands_active
             read(unit=input_array(block_start+i-1),fmt=*) band_no(i)
          end do
          call fdf_endblock
       else
          call cq_abort("You specified bands with IO.maxnoWF but didn't give the WaveFunctionsOut block")
       end if
       flag_wf_range = .false.
    else
       if(abs(E_wf_max-E_wf_min)>1e-8_double) then
          flag_wf_range = .true.
          flag_wf_range_Ef = fdf_boolean('IO.WFRangeRelative',.true.)
       else
          E_wf_min = -BIG
          E_wf_max =  BIG
          flag_wf_range = .true.
          flag_wf_range_Ef = fdf_boolean('IO.WFRangeRelative',.true.)
          write(*,fmt='(2x,"No range specified for bands output; assuming all bands")')
       end if
    end if
    return
  end subroutine read_wf_output_spec

  ! Input for the Berry-phase jobs (pol, dpo, bec)
  subroutine read_berry_input

    use datatypes
    use numbers
    use local, only: berry_mp, berry_mp_shift, berry_direction, berry_nocc_in, berry_net_charge, &
         berry_file, berry_n_runs, berry_runs, bec_disp_tol, flag_bec_asr, i_job, berry_table_mb, berry_max_mem_mb, berry_overlap, &
         flag_berry_check_matrices, berry_ortho_tol
    use input_module
    use dimens, only: r_super_x, r_super_y, r_super_z
    use io_module, only: cell_nonortho
    use GenComms, only: cq_abort

    implicit none

    logical :: mp_mesh, flag_gamma
    real(double) :: dk
    integer :: i, j, n
    character(len=256) :: run_line
    character(len=10) :: basis_string

    berry_file = fdf_string(80,'Process.BerryFile','BerryPolarisation.dat')
    if(i_job==9 .or. i_job==12) then
       ! The coefficients must be on the PAOs.  PostProcessCQ sets the number of
       ! support functions to the PAO count itself, so the basis is checked here.
       basis_string = fdf_string(10,'Basis.BasisSet','PAOs')
       if(leqi(basis_string,'blips')) call cq_abort("Berry phase: Basis.BasisSet blips is not supported "// &
            "(the wavefunction coefficients are on the blip support functions, not on the PAOs)")
       if(fdf_boolean('Basis.MultisiteSF',.false.)) call cq_abort("Berry phase: multi-site support "// &
            "functions (Basis.MultisiteSF T) have not been tested with the Berry-phase jobs")
       ! Only the diagonal of the cell is read: a skewed cell would be wrong silently
       if(cell_nonortho>1.0e-8_double) call cq_abort("Berry phase: the cell is not orthorhombic "// &
            "(off-diagonal cell components, or PDB angles /= 90); this version supports orthorhombic "// &
            "cells only (general cells: branch berry-phase-general-cells)")
       ! The k-point mesh, rebuilt exactly as in Conquest (initial_read_module)
       mp_mesh = fdf_boolean('Diag.MPMesh',.false.)
       if(.not.mp_mesh) call cq_abort("Berry phase needs a Monkhorst-Pack mesh (Diag.MPMesh T)")
    end if
    if(i_job==9) then
       flag_gamma = fdf_boolean('Diag.GammaCentred',.false.)
       dk = fdf_double('Diag.dk',zero)
       if(dk>zero) then
          berry_mp(1) = ceiling(two*pi/(dk*r_super_x))
          berry_mp(2) = ceiling(two*pi/(dk*r_super_y))
          berry_mp(3) = ceiling(two*pi/(dk*r_super_z))
       else
          berry_mp(1) = fdf_integer('Diag.MPMeshX',1)
          berry_mp(2) = fdf_integer('Diag.MPMeshY',1)
          berry_mp(3) = fdf_integer('Diag.MPMeshZ',1)
       end if
       if(any(berry_mp<1)) call cq_abort("Berry phase: k-point mesh must be positive")
       if(flag_gamma) then
          berry_mp_shift = zero
          do i = 1, 3
             if(modulo(berry_mp(i),2)==0) berry_mp_shift(i) = half/real(berry_mp(i),double)
          end do
       else
          berry_mp_shift(1) = fdf_double('Diag.MPShiftX',zero)
          berry_mp_shift(2) = fdf_double('Diag.MPShiftY',zero)
          berry_mp_shift(3) = fdf_double('Diag.MPShiftZ',zero)
          do i = 1, 3
             if(berry_mp_shift(i)>=one) berry_mp_shift(i) = berry_mp_shift(i) - one
          end do
       end if
       berry_direction = fdf_integer('Process.BerryDirection',0)
       if(berry_direction<0 .or. berry_direction>3) &
            call cq_abort("Process.BerryDirection must be 0 (all), 1, 2 or 3: ",berry_direction)
       berry_nocc_in(1) = fdf_integer('Process.BerryNumOccupied',0)
       berry_nocc_in(2) = fdf_integer('Process.BerryNumOccupiedDown',berry_nocc_in(1))
       if(any(berry_nocc_in<0)) call cq_abort("Process.BerryNumOccupied and Process.BerryNumOccupiedDown "// &
            "must not be negative (0: count the bands below Ef) ", berry_nocc_in(1), berry_nocc_in(2))
       berry_net_charge = fdf_double('General.NetCharge',zero)
       berry_table_mb = fdf_double('Process.BerryTableMB',4000.0_double)
       berry_max_mem_mb = fdf_double('Process.BerryMaxMemoryMB',0.0_double)
       berry_overlap = fdf_string(8,'Process.BerryOverlap','grid')
       flag_berry_check_matrices = fdf_boolean('Process.BerryCheckMatrices',.false.)
       berry_ortho_tol = fdf_double('Process.BerryOrthoTolerance',1.0e-4_double)
       if(.not.(berry_ortho_tol>zero .and. berry_ortho_tol<=huge(zero))) &
            call cq_abort("Process.BerryOrthoTolerance must be a positive number")
       if(leqi(berry_overlap,'grid')) then
          berry_overlap = 'grid'
       else if(leqi(berry_overlap,'matrix')) then
          berry_overlap = 'matrix'
       else if(leqi(berry_overlap,'expand')) then
          berry_overlap = 'expand'
       else if(leqi(berry_overlap,'analytic')) then
          berry_overlap = 'analytic'
       else
          call cq_abort("Process.BerryOverlap must be grid, matrix, expand or analytic: "//trim(berry_overlap))
       end if
    else if(i_job==12) then
       call read_displacement_input
    else
       ! Directories holding the data files, one per line (first = reference)
       if(fdf_block('Process.PolarisationRuns')) then
          n = 0
          do i = block_start, block_end
             run_line = adjustl(input_array(i))
             if(len_trim(run_line)==0 .or. run_line(1:1)=='#') cycle
             n = n + 1
          end do
          berry_n_runs = n
          allocate(berry_runs(n))
          n = 0
          do i = block_start, block_end
             run_line = adjustl(input_array(i))
             if(len_trim(run_line)==0 .or. run_line(1:1)=='#') cycle
             n = n + 1
             j = scan(trim(run_line),' '//achar(9))
             if(j>0) run_line = run_line(1:j-1)
             berry_runs(n) = trim(run_line)
          end do
          call fdf_endblock
       else
          call cq_abort("Process.Job dpo/bec needs the block Process.PolarisationRuns (one directory per line)")
       end if
       bec_disp_tol = fdf_double('Process.BECDispTolerance',1.0e-5_double)
       if(.not.(bec_disp_tol>zero)) call cq_abort("Process.BECDispTolerance must be positive")
       flag_bec_asr = fdf_boolean('Process.BECApplyASR',.false.)
    end if
    return
  end subroutine read_berry_input

  ! Input for the displaced runs (Process.Job dis)
  subroutine read_displacement_input

    use local, only: bec_delta, bec_directory, bec_coord_file, flag_bec_one_sided, bec_atoms, bec_disp_tol
    use input_module
    use numbers
    use io_module, only: pdb_format
    use GenComms, only: cq_abort, cq_warn

    implicit none

    character(len=80) :: proc_coords
    character(len=6) :: run_type
    integer :: i, n, ios

    if(pdb_format) call cq_abort("Process.Job dis needs a Conquest coordinate file (IO.PdbIn F)")
    ! The runs would give no wavefunctions, and job pol would stop in every one of them
    if(.not.fdf_boolean('IO.outputWF',.false.)) call cq_abort("Process.Job dis: the reference input does not "// &
         "write the wavefunctions that job pol needs (IO.outputWF T)")
    run_type = fdf_string(6,'AtomMove.TypeOfRun','static')
    if(.not.leqi(run_type,'static')) call cq_warn("read_displacement_input", &
         "AtomMove.TypeOfRun is not static: the displaced atoms would move")
    bec_coord_file = fdf_string(80,'IO.Coordinates',' ')
    proc_coords = fdf_string(80,'Process.Coordinates',bec_coord_file)
    if(proc_coords/=bec_coord_file) call cq_warn("read_displacement_input", "The structure in IO.Coordinates "// &
         "is used, not the one in Process.Coordinates (which is removed from the new inputs)")
    bec_directory = fdf_string(80,'Process.BECDirectory','bec')
    bec_delta = fdf_double('Process.BECDelta',0.02_double)
    bec_disp_tol = fdf_double('Process.BECDispTolerance',1.0e-5_double)
    if(.not.(bec_delta>bec_disp_tol .and. bec_delta<=huge(zero))) call cq_abort( &
         "Process.BECDelta (bohr) must be larger than Process.BECDispTolerance ", bec_delta, bec_disp_tol)
    flag_bec_one_sided = fdf_boolean('Process.BECOneSided',.false.)
    if(fdf_block('Process.BECAtoms')) then
       n = 1 + block_end - block_start
       if(n<1) call cq_abort("Process.BECAtoms: no atoms given (one number per line)")
       allocate(bec_atoms(n))
       do i = 1, n
          read(unit=input_array(block_start+i-1),fmt=*,iostat=ios) bec_atoms(i)
          if(ios/=0) call cq_abort("Process.BECAtoms: cannot read "//trim(input_array(block_start+i-1)))
       end do
       call fdf_endblock
    end if
    return
  end subroutine read_displacement_input

  ! We read in the block positions
  subroutine read_block_input

    use datatypes
    use numbers, ONLY: very_small
    use local, ONLY: nblockx, nblocky, nblockz, block_store, nprocs, block_size_x, block_size_y, block_size_z, &
         grid_x, grid_y, grid_z, nptsx, nptsy, nptsz, stm_z_min, stm_z_max, stm_x_min, stm_x_max, &
         stm_y_min, stm_y_max, nxmin, nymin, nzmin, gpv
    use dimens, ONLY: r_super_x, r_super_y, r_super_z, volume
    use block_module, only: n_pts_in_block, in_block_x,in_block_y,in_block_z
    use GenComms, only: cq_abort
    !use units, ONLY: BohrToAng

    implicit none

    integer :: proc, idum, idum2, iblock, blocks_on_proc, ind_group, ios
    real(double) :: BohrToAng

    BohrToAng = 1.0_double

    write(*,fmt='(2x,"Opening block file: ",a)') block_file
    open(unit=17,file=block_file,status='old',iostat=ios)
    if(ios/=0) call cq_abort("Cannot open the block file "//trim(block_file))
    ! Numbers of blocks in x/y/z
    read(17,*) nblockx,nblocky,nblockz
    write(*,fmt='(4x,"Blocks in x, y, z: ",3i5)') nblockx,nblocky,nblockz
    ! Physical size of blocks in bohr
    block_size_x = BohrToAng*r_super_x/real(nblockx,double)
    block_size_y = BohrToAng*r_super_y/real(nblocky,double)
    block_size_z = BohrToAng*r_super_z/real(nblockz,double)
    write(*,'(4x,"Block sizes in bohr: ",3f12.5)') block_size_x, block_size_y, block_size_z
    ! Grid spacing in bohr
    grid_x = BohrToAng*r_super_x/real(nblockx*in_block_x,double)
    grid_y = BohrToAng*r_super_y/real(nblocky*in_block_y,double)
    grid_z = BohrToAng*r_super_z/real(nblockz*in_block_z,double)
    ! Cell volume
    volume = BohrToAng*BohrToAng*BohrToAng*r_super_x*r_super_y*r_super_z
    ! Number of points in the area that the user has specified
    nptsx = floor(BohrToAng*(stm_x_max - stm_x_min)/grid_x+very_small)
    nptsy = floor(BohrToAng*(stm_y_max - stm_y_min)/grid_y+very_small)
    nptsz = floor(BohrToAng*(stm_z_max - stm_z_min)/grid_z+very_small)
    write(*,fmt='(4x,"Points in user-specified area: ",3i5)') nptsx,nptsy,nptsz
    gpv = volume/real(nptsx*nptsy*nptsz,double)
    ! Work out starting grid points in user area
    nxmin = floor(BohrToAng*stm_x_min/grid_x)  ! + very_small? (2025.Jan.8 TM)
    if(stm_x_min - grid_x*real(nxmin,double)>1e-3) nxmin = nxmin + 1
    nymin = floor(BohrToAng*stm_y_min/grid_y)
    if(stm_y_min - grid_y*real(nymin,double)>1e-3) nymin = nymin + 1
    nzmin = floor(BohrToAng*stm_z_min/grid_z)
    if(stm_z_min - grid_z*real(nzmin,double)>1e-3) nzmin = nzmin + 1
    read(17,*) nprocs
    write(*,fmt='(2x,"Original run on ",i8," processors")') nprocs
    ! Allocate array of types
    allocate(block_store(nprocs))
    ! Loop over processors
    do proc = 1,nprocs
       ! Read from make_blk
       read(17,*) idum,blocks_on_proc,idum2
       if(idum/=proc) write(*,*) 'Proc mismatch in block file: ',idum,proc
       allocate(block_store(proc)%nx(blocks_on_proc),block_store(proc)%ny(blocks_on_proc), &
            block_store(proc)%nz(blocks_on_proc),block_store(proc)%num(blocks_on_proc), &
            block_store(proc)%active(blocks_on_proc))
       block_store(proc)%process = idum
       block_store(proc)%num_blocks = blocks_on_proc
       ! Allocate num, x, y, z for proc
       do iblock=1, blocks_on_proc
          read(17,*) idum,ind_group
          block_store(proc)%num(iblock) = ind_group
          block_store(proc)%nx(iblock) = 1+(ind_group-1)/(nblocky*nblockz)
          block_store(proc)%ny(iblock) = 1+(ind_group-1-(block_store(proc)%nx(iblock)-1)*nblocky*nblockz)/nblockz
          block_store(proc)%nz(iblock) = ind_group - (block_store(proc)%nx(iblock)-1)*nblocky*nblockz - &
               (block_store(proc)%ny(iblock)-1)*nblockz
       end do
    end do
    close(unit=17)
    return
  end subroutine read_block_input

  ! We read in the block positions
  subroutine read_nprocs_from_blocks

    use datatypes
    use local, ONLY: nprocs
    use GenComms, only: cq_abort

    implicit none

    integer :: proc, idum, idum2, iblock, blocks_on_proc, ind_group, nblockx,nblocky,nblockz, ios

    write(*,fmt='(2x,"Opening block file: ",a)') block_file
    open(unit=17,file=block_file,status='old',iostat=ios)
    if(ios/=0) call cq_abort("Cannot open the block file "//trim(block_file))
    ! Numbers of blocks in x/y/z
    read(17,*) nblockx,nblocky,nblockz
    read(17,*) nprocs
    write(*,fmt='(2x,"Original run on ",i8," processors")') nprocs
    close(unit=17)
    return
  end subroutine read_nprocs_from_blocks

  subroutine read_eigenvalues

    use datatypes
    use numbers
    use local, ONLY: nkp, n_eval_window, efermi, kx, ky, kz, wtk, efermi, stm_bias, stm_broad, &
         n_bands_active, eigenvalues, band_no, flag_only_charge, flag_by_kpoint, E_wf_min, E_wf_max, &
         flag_wf_range, n_bands_total, band_active_kp, band_active_all, n_bands_process, band_proc_no, &
         band_full_to_active, i_job, occupations, occ_missing
    use units, ONLY: HaToeV
    use global_module, only: flag_wf_range_Ef, nspin
    use GenComms, only: cq_abort

    implicit none

    ! Local variables
    integer :: idum, n_evals,i_kp,i_eval, i, i_spin, i_low, i_high, ios
    real(double), dimension(2) :: Emin, Emax
    real(double) :: eval, Eband
    integer, dimension(:), allocatable :: active_bands
    real(double), dimension(:,:),allocatable :: tmp_evals ! Read and store
    character(len=80) :: str, str2

    open(unit=17,file='eigenvalues.dat',status='old',iostat=ios)
    if(ios/=0) call cq_abort("Cannot open eigenvalues.dat")
    read(17,*) str,n_evals,str2,idum
    n_bands_total = n_evals
    if(i_job==7 .and. n_bands_active==0) then
       n_bands_active = n_bands_total
    end if
    if(idum/=nkp) then
       write(*,fmt='(4x,"Reading k-points from eigenvalues file, not setting from input file")')
       nkp = idum
    end if
    ! Fermi level
    efermi = zero
    if(nspin==1) then
       read(17,fmt='(a6,f18.10)') str,efermi(1)
       write(*,fmt='(4x,"Fermi level: ",f12.5," Ha   (=",f10.3," eV)")') efermi(1), efermi(1)*HaToeV
    else
       read(17,fmt='(a6,2f18.10)') str,efermi(1), efermi(2)
       write(*,fmt='(4x,"Fermi levels: ",2f12.5," Ha   (=",2f10.3," eV)")') efermi, efermi*HaToeV
    end if
    if(i_job==9 .and. .not.all(abs(efermi)<=huge(zero))) call cq_abort("eigenvalues.dat: Fermi level is not "// &
         "a finite number")
    read(17,*) str
    ! Allocate memory
    allocate(kx(nkp),ky(nkp),kz(nkp),wtk(nkp))
    allocate(eigenvalues(n_evals,nkp,nspin), band_active_kp(n_evals,nkp,nspin), band_active_all(n_evals,nspin))
    allocate(band_full_to_active(n_evals))
    if(i_job==9) then
       allocate(occupations(n_evals,nkp,nspin))
       occupations = occ_missing
    end if
    band_full_to_active = 0
    eigenvalues = zero
    band_active_kp = 0
    band_active_all = 0
    ! Active bands lie within the energy window specified for STM images
    Emin = E_wf_min
    Emax = E_wf_max
    if(flag_wf_range_Ef) then
       Emin = efermi + Emin
       Emax = efermi + Emax
    end if
    if(flag_wf_range) then
       if(nspin==1) then
          write(*,fmt='(2x,"Reading bands between ",e12.3,"Ha and ",e12.3,"Ha")') Emin(1), Emax(1)
       else
          write(*,fmt='(2x,"SpinU reading bands between ",e12.3,"Ha and ",e12.3,"Ha")') Emin(1), Emax(1)
          write(*,fmt='(2x,"SpinD reading bands between ",e12.3,"Ha and ",e12.3,"Ha")') Emin(2), Emax(2)
       end if
    end if
    ! Now loop over k-points and read eigenvalues
    i_low = n_evals+1
    i_high = 0
    do i_spin = 1, nspin
       do i_kp = 1,nkp
          read(17,*) idum,kx(i_kp),ky(i_kp),kz(i_kp),wtk(i_kp)
          do i_eval = 1,n_evals
             if(i_job==9) then
                ! Berry phase: also the occupation (third column), which files
                ! from early versions of CONQUEST do not have
                read(17,'(a)',iostat=ios) str
                if(ios/=0) call cq_abort("eigenvalues.dat: file too short (k-point, band) ", i_kp, i_eval)
                ! '/' would end the read early, '*' is a repeat count or an overflow, ',' can skip a value
                if(scan(str,'/*,')>0) call cq_abort("eigenvalues.dat: unreadable line "//trim(str))
                read(str,*,iostat=ios) idum, eval
                if(ios/=0 .or. idum/=i_eval) call cq_abort("eigenvalues.dat: cannot read the band "// &
                     "(k-point, band) ", i_kp, i_eval)
                if(.not.(abs(eval)<=huge(eval))) call cq_abort("eigenvalues.dat: eigenvalue is not a finite "// &
                     "number (k-point, band) ", i_kp, i_eval)
                read(str,*,iostat=ios) idum, eval, occupations(i_eval,i_kp,i_spin)
                if(ios<0) then
                   occupations(i_eval,i_kp,i_spin) = occ_missing
                else if(ios>0 .or. .not.(abs(occupations(i_eval,i_kp,i_spin))<=two)) then
                   call cq_abort("eigenvalues.dat: unreadable occupation (k-point, band) ", i_kp, i_eval)
                end if
             else
                read(17,*) idum, eval
             end if
             eigenvalues(i_eval,i_kp,i_spin) = eval
             if(flag_wf_range) then
                if(eval>=Emin(i_spin).AND.eval<=Emax(i_spin)) then
                   band_active_kp(i_eval, i_kp, i_spin) = 1
                   band_active_all(i_eval, i_spin) = 1
                   if(i_eval<i_low) i_low = i_eval
                   if(i_eval>i_high) i_high = i_eval
                end if
             end if
          end do
       end do
       if(flag_wf_range) then
          if(i_job==9 .and. i_high<i_low) call cq_abort("No eigenvalue in the window of bands written "// &
               "out (IO.min_wf_E, IO.max_wf_E)")
          write(*,fmt='(2x,"Bands ",I5," to ",I5," were written out by CONQUEST")') i_low, i_high
          n_bands_active = i_high - i_low + 1
       else
          do i_eval=1,n_bands_active
             if(band_no(i_eval)<1 .or. band_no(i_eval)>n_evals) call cq_abort("Band number in "// &
                  "WaveFunctionsOut outside 1..number of eigenvalues: ", band_no(i_eval), n_evals)
             if(count(band_no(1:n_bands_active)==band_no(i_eval))>1) call cq_abort("Band number "// &
                  "repeated in WaveFunctionsOut: ", band_no(i_eval))
             band_active_kp(band_no(i_eval),:,i_spin) = 1
             band_active_all(band_no(i_eval),i_spin) = 1
             band_full_to_active(band_no(i_eval)) = i_eval
          end do
          write(*,fmt='(2x,"Active bands: ",(I5))') band_no
       end if
    end do
    if(flag_wf_range) then
       allocate(band_no(n_bands_active))
       do i_eval = 1, n_bands_active
          band_no(i_eval) = i_low + i_eval - 1
          band_full_to_active(i_low+i_eval-1) = i_eval
       end do
    end if
    close(unit=17)
    !n_bands_active = sum(band_active_all)
  end subroutine read_eigenvalues

  ! Here we will read ALL the bands written out by Conquest (n_bands_active).
  ! Atom indices from the files are range-checked.  With check (Berry phase)
  ! the eigenvalue stored with each band must match eigenvalues.dat (so that
  ! coefficients from another run or structure are refused), every atom must
  ! appear exactly once per band, k-point and spin, every coefficient must be a
  ! finite number (so must the eigenvalues), and the coefficient array
  ! is checked against Process.BerryMaxMemoryMB before it is allocated.
  subroutine read_psi_coeffs(stub, check)

    use datatypes
    use numbers
    use species_module, ONLY: nsf_species
    use global_module, ONLY: ni_in_cell, species_glob, nspin
    use local, ONLY: nkp, nprocs, n_bands_active, band_active_kp, eigenvalues, evec_coeff, n_bands_active, band_no, &
         berry_max_mem_mb
    use io_module, ONLY: flag_MatrixFile_BinaryFormat
    use GenComms, ONLY: cq_abort

    implicit none

    ! Passed variables
    character(len=*) :: stub
    logical, optional :: check

    ! Local variables
    integer :: i_sf, i_proc, i_kp, i, i_band, i_prim, n_prim, i_glob, i_atom, i_spin, stat, ios
    real(double) :: eval, mb
    real(double), parameter :: eval_tol = 1.0e-8_double   ! eigenvalues.dat holds 1e-10 Ha
    complex(double_cplx) :: coeff
    character(len=80) :: filename, str
    logical :: chk
    logical, allocatable, dimension(:,:,:,:) :: seen

    chk = .false.
    if(present(check)) chk = check
    ! Allocate space
    mb = 16.0_double*real(maxval(nsf_species),double)*real(ni_in_cell,double)*real(n_bands_active,double)* &
         real(nkp,double)*real(nspin,double)/1.0e6_double
    if(chk .and. berry_max_mem_mb>zero .and. mb>berry_max_mem_mb) call cq_abort("Wavefunction "// &
         "coefficients (MB) exceed Process.BerryMaxMemoryMB ", mb, berry_max_mem_mb)
    allocate(evec_coeff(maxval(nsf_species), ni_in_cell, n_bands_active, nkp, nspin), STAT=stat)
    if(stat/=0) call cq_abort("Cannot allocate the wavefunction coefficients (MB) ", mb)
    evec_coeff = zero
    if(chk) then
       allocate(seen(ni_in_cell, n_bands_active, nkp, nspin))
       seen = .false.
    end if
    if(flag_MatrixFile_BinaryFormat) then
       ! Read coefficients
       do i_spin = 1, nspin
          do i_proc = 1, nprocs
             if(nspin==1) then
                write(filename,'(a,I0.7,"WF.dat")') trim(stub),i_proc
             else
                write(filename,'(a,I0.7,"WF",I0.1,".dat")') trim(stub),i_proc, i_spin
             end if
             open(unit=17,file=filename,form='unformatted',status='old',iostat=ios)
             if(ios/=0) call cq_abort("Cannot open the wavefunction file "//trim(filename))
             do i_kp = 1, nkp
                read(17) n_prim ! Number of atoms on process
                do i_band = 1, n_bands_active
                   if(band_active_kp(band_no(i_band), i_kp, i_spin) == 1) then
                      read(17) i, eval
                      if(i/=band_no(i_band)) call cq_abort("Wavefunction file does not match the "// &
                           "bands expected from WaveFunctionsOut/IO.maxnoWF: file, expected ", i, band_no(i_band))
                      if(chk) then
                         if(.not.(abs(eval)<=huge(eval))) call cq_abort("Wavefunction file "//trim(filename)// &
                              ": eigenvalue is not a finite number for band, k-point ", i, i_kp)
                         if(abs(eval-eigenvalues(i,i_kp,i_spin))>eval_tol) call cq_abort("Wavefunction "// &
                              "file "//trim(filename)//" does not belong to this run: its eigenvalue differs "// &
                              "from eigenvalues.dat (Ha) ", eval, eigenvalues(i,i_kp,i_spin))
                      end if
                      ! Loop over primary atoms
                      do i_prim = 1, n_prim
                         read(17) i_atom ! Global number of atom
                         if(i_atom<1 .or. i_atom>ni_in_cell) call cq_abort("Atom index out of range in "// &
                              trim(filename)//": ", i_atom, ni_in_cell)
                         if(chk) then
                            if(seen(i_atom,i_band,i_kp,i_spin)) call cq_abort("Wavefunction files: "// &
                                 "atom repeated (atom, k-point) ", i_atom, i_kp)
                            seen(i_atom,i_band,i_kp,i_spin) = .true.
                         end if
                         ! Loop over SFs
                         do i_sf = 1, nsf_species(species_glob(i_atom))
                            read(17) evec_coeff(i_sf, i_atom, i_band, i_kp, i_spin)
                         end do ! nsf
                      end do ! n_prim primary atoms
                   end if
                end do ! bands
             end do ! nkp kpoints
             close(unit=17)
          end do! nprocs processes
       end do ! i_spin = nspin
    else
       ! Read coefficients
       do i_spin = 1, nspin
          do i_proc = 1, nprocs
             if(nspin==1) then
                write(filename,'(a,I0.7,"WF.dat")') trim(stub),i_proc
             else
                write(filename,'(a,I0.7,"WF",I0.1,".dat")') trim(stub),i_proc, i_spin
             end if
             open(unit=17,file=filename,status='old',iostat=ios)
             if(ios/=0) call cq_abort("Cannot open the wavefunction file "//trim(filename))
             do i_kp = 1, nkp
                read(17,*) n_prim ! Number of atoms on process
                do i_band = 1, n_bands_active
                   if(band_active_kp(band_no(i_band), i_kp, i_spin) == 1) then
                      read(17,*) i, eval
                      if(i/=band_no(i_band)) call cq_abort("Wavefunction file does not match the "// &
                           "bands expected from WaveFunctionsOut/IO.maxnoWF: file, expected ", i, band_no(i_band))
                      if(chk) then
                         if(.not.(abs(eval)<=huge(eval))) call cq_abort("Wavefunction file "//trim(filename)// &
                              ": eigenvalue is not a finite number for band, k-point ", i, i_kp)
                         if(abs(eval-eigenvalues(i,i_kp,i_spin))>eval_tol) call cq_abort("Wavefunction "// &
                              "file "//trim(filename)//" does not belong to this run: its eigenvalue differs "// &
                              "from eigenvalues.dat (Ha) ", eval, eigenvalues(i,i_kp,i_spin))
                      end if
                      ! Loop over primary atoms
                      do i_prim = 1, n_prim
                         read(17,*) i_atom ! Global number of atom
                         if(i_atom<1 .or. i_atom>ni_in_cell) call cq_abort("Atom index out of range in "// &
                              trim(filename)//": ", i_atom, ni_in_cell)
                         if(chk) then
                            if(seen(i_atom,i_band,i_kp,i_spin)) call cq_abort("Wavefunction files: "// &
                                 "atom repeated (atom, k-point) ", i_atom, i_kp)
                            seen(i_atom,i_band,i_kp,i_spin) = .true.
                         end if
                         ! Loop over SFs
                         do i_sf = 1, nsf_species(species_glob(i_atom))
                            read(17,*) evec_coeff(i_sf, i_atom, i_band, i_kp, i_spin)
                         end do ! nsf
                      end do ! n_prim primary atoms
                   end if
                end do ! bands
             end do ! nkp kpoints
             close(unit=17)
          end do! nprocs processes
       end do ! i_spin = nspin
    end if ! Binary format
    if(chk) then
       ! Every atom once for every band read (bands inactive at a k-point stay 0)
       do i_spin = 1, nspin
          do i_kp = 1, nkp
             do i_band = 1, n_bands_active
                if(band_active_kp(band_no(i_band), i_kp, i_spin) /= 1) cycle
                if(.not.all(seen(:,i_band,i_kp,i_spin))) call cq_abort("Wavefunction files: an atom is "// &
                     "missing for band, k-point ", band_no(i_band), i_kp)
                if(.not.all(abs(evec_coeff(:,:,i_band,i_kp,i_spin))<=huge(mb))) call cq_abort("Wavefunction "// &
                     "files: a coefficient is not a finite number for band, k-point ", band_no(i_band), i_kp)
             end do
          end do
       end do
       deallocate(seen)
    end if
  end subroutine read_psi_coeffs

  subroutine allocate_species_vars

    use numbers
    use dimens,         only: atomicnum, RadiusSupport, RadiusAtomf, InvSRange
    use memory_module,  only: reg_alloc_mem, type_dbl
    use species_module, only: charge, charge_up, charge_dn
    use species_module, only: mass, npao_species, type_species, nsf_species
    use species_module, only: species_label, species_file, n_species
    use GenComms,       only: cq_abort

    implicit none

    ! Local variables
    integer        :: stat

    allocate(npao_species(n_species),STAT=stat)
    allocate(nsf_species(n_species),STAT=stat)
    nsf_species = zero
    allocate(type_species(n_species),STAT=stat)
    allocate(atomicnum(n_species),STAT=stat)
    allocate(RadiusSupport(n_species),STAT=stat)
    RadiusSupport = zero
    allocate(InvSRange(n_species),STAT=stat)
    allocate(RadiusAtomf(n_species),STAT=stat)
    RadiusAtomf = zero
    if(stat/=0) call cq_abort("Error allocating atomicnum in allocate_species_vars: ",n_species,stat)
    allocate(charge(n_species),STAT=stat)
    allocate(charge_up(n_species),STAT=stat)
    allocate(charge_dn(n_species),STAT=stat)
    charge_up = zero
    charge_dn = zero
    if(stat/=0) call cq_abort("Error allocating charge in allocate_species_vars: ",                  n_species,stat)
    allocate(mass(n_species),STAT=stat)
    if(stat/=0) call cq_abort("Error allocating mass in allocate_species_vars: ",                    n_species,stat)
    allocate(species_label(n_species),STAT=stat)
    if(stat/=0) call cq_abort("Error allocating species_label in allocate_species_vars: ",           n_species,stat)
    allocate(species_file(n_species),STAT=stat)
    if(stat/=0) call cq_abort("Error allocating species_file in allocate_species_vars: ",            n_species,stat)
    return
  end subroutine allocate_species_vars

  ! Outputs of an earlier Berry-phase job must not survive a failed run, so they
  ! are removed as soon as the job is known, before anything else can fail:
  ! pol (or ber): Process.BerryFile (only if it is a Berry-phase data file; any other
  ! file at that path stops the job); bec: BEC_extended.xyz and BEC_tensors.json
  subroutine clear_berry_outputs

    use input_module, only: fdf_string, leqi
    use GenComms, only: inode, ionode, my_barrier

    implicit none

    character(len=3) :: job
    character(len=80) :: filename

    job = fdf_string(3,'Process.Job','pos')
    ! One process removes the files; the others wait, then check_serial (berry_module) stops the job
    if(inode/=ionode) then
       call my_barrier
       return
    end if
    if(leqi(job,'pol') .or. leqi(job,'ber')) then ! The names read_input accepts
       filename = fdf_string(80,'Process.BerryFile','BerryPolarisation.dat')
       call check_berry_output(trim(filename))
       call remove_file(trim(filename))
    else if(leqi(job,'bec')) then
       call remove_file('BEC_extended.xyz')
       call remove_file('BEC_tensors.json')
    end if
    call my_barrier
    return
  end subroutine clear_berry_outputs

  subroutine check_berry_output(filename)

    use input_module, only: io_assign, io_close
    use GenComms, only: cq_abort

    implicit none

    character(len=*), intent(in) :: filename

    integer :: lun, ios
    logical :: exists
    character(len=80) :: first

    inquire(file=filename, exist=exists)
    if(.not.exists) return
    first = ' '
    call io_assign(lun)
    open(unit=lun, file=filename, status='old', iostat=ios)
    if(ios==0) read(lun,'(a)',iostat=ios) first
    call io_close(lun)
    if(index(first,'# CONQUEST PostProcessCQ Berry-phase polarisation data')/=1) call cq_abort( &
         "Berry phase: Process.BerryFile names an existing file that is not a Berry-phase data file; "// &
         "not overwriting "//filename)
    return
  end subroutine check_berry_output

  subroutine remove_file(filename)

    use input_module, only: io_assign, io_close
    use GenComms, only: cq_abort

    implicit none

    character(len=*), intent(in) :: filename

    integer :: lun, ios
    logical :: exists

    inquire(file=filename, exist=exists)
    if(.not.exists) return
    call io_assign(lun)
    open(unit=lun, file=filename, status='old', iostat=ios)
    if(ios==0) close(unit=lun, status='delete', iostat=ios)
    call io_close(lun)
    inquire(file=filename, exist=exists)
    if(ios/=0 .or. exists) call cq_abort("Berry phase: cannot remove the output of an earlier run: "//filename)
    write(*,fmt='(4x,"Removed ",a," from an earlier run")') filename
    return
  end subroutine remove_file

end module read
