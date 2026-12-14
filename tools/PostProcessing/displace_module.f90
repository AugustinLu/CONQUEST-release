! Input for finite-difference Born effective charges (Process.Job dis): run
! directories with one atom moved at a time, read back by Process.Job bec
module displace

  use datatypes

  implicit none

  private
  public :: process_displacements

  integer, parameter :: line_len = 1024, name_len = 256

contains

  ! -----------------------------------------------------------
  ! Subroutine process_displacements
  ! -----------------------------------------------------------
  !
  ! Run in the directory of the reference calculation.  Creates the directory
  ! Process.BECDirectory with
  !   ref                     the undisplaced structure
  !   a0001_x_p, a0001_x_m    atom 1 moved by +delta and -delta along x, ...
  !   Conquest_input          for the last step (Process.Job bec)
  ! Each run directory gets Conquest_input (Process.Job pol), the coordinates
  ! and the ion files.  Conquest is not started.
  !
  subroutine process_displacements

    use numbers
    use local, only: bec_delta, bec_directory, bec_coord_file, flag_bec_one_sided, bec_atoms, berry_file
    use global_module, only: flag_fractional_atomic_coords
    use species_module, only: n_species, species_label, species_file, species_from_files
    use units, only: dist_conv
    use GenComms, only: cq_abort, numprocs

    implicit none

    integer :: natoms, i, j, k, s, n_runs, n_signs, n_ion, n_text
    integer, allocatable, dimension(:) :: species, atoms
    logical, allocatable, dimension(:,:) :: move
    real(double), dimension(3,3) :: cell
    real(double) :: step
    real(double), allocatable, dimension(:,:) :: pos, new
    character(len=1), dimension(3), parameter :: axis = (/'x','y','z'/)
    character(len=1), dimension(2), parameter :: tag = (/'p','m'/)
    character(len=name_len) :: coord_name, top
    character(len=name_len), allocatable, dimension(:) :: runs, ion
    character(len=line_len), allocatable, dimension(:) :: text

    if(numprocs>1) call cq_abort("Process.Job dis runs on one MPI process. Processes: ", numprocs)
    ! Names
    top = bec_directory
    do while(len_trim(top)>1 .and. top(max(1,len_trim(top)):max(1,len_trim(top)))=='/')
       top(len_trim(top):) = ' '
    end do
    call check_name("Process.BECDirectory", top)
    coord_name = bec_coord_file(index(bec_coord_file,'/',back=.true.)+1:)
    call check_name("IO.Coordinates", coord_name)
    if(index(trim(berry_file),'/')>0) call cq_abort("Process.BerryFile must be a plain file name: "// &
         "each run directory needs its own data file")
    ! Ion files, with the names Conquest will use; absolute paths are valid in every directory
    allocate(ion(n_species))
    n_ion = 0
    do i = 1, n_species
       if(species_from_files) then
          ion(n_ion+1) = species_file(i)
          if(species_file(i)(1:1)=='/') cycle
       else
          ion(n_ion+1) = trim(species_label(i))//'.ion'
       end if
       if(any(ion(1:n_ion)==ion(n_ion+1))) cycle
       n_ion = n_ion + 1
       call check_name("Ion file", ion(n_ion))
       if(index('/'//trim(ion(n_ion))//'/','/../')>0) call cq_abort("Process.Job dis: the ion file "// &
            trim(ion(n_ion))//" is outside this directory; copy it here or give its full path")
    end do
    if(any(ion(1:n_ion)==coord_name) .or. any(ion(1:n_ion)==berry_file) .or. coord_name==berry_file .or. &
         coord_name=='Conquest_input' .or. berry_file=='Conquest_input') call cq_abort( &
         "Process.Job dis: the coordinate, ion and Berry-phase data files need different names")
    ! Structure and atoms to move
    call read_structure(trim(bec_coord_file), cell, natoms, pos, species, move)
    if(allocated(bec_atoms)) then
       if(any(bec_atoms<1) .or. any(bec_atoms>natoms)) call cq_abort( &
            "Process.BECAtoms: atom numbers must be between 1 and ", natoms)
       do i = 2, size(bec_atoms)
          if(any(bec_atoms(1:i-1)==bec_atoms(i))) call cq_abort("Process.BECAtoms: repeated atom ", bec_atoms(i))
       end do
       allocate(atoms(size(bec_atoms)))
       atoms = bec_atoms
    else
       allocate(atoms(natoms))
       atoms = (/(i,i=1,natoms)/)
    end if
    call read_text(text, n_text)
    ! Directories and files
    n_signs = 2
    if(flag_bec_one_sided) n_signs = 1
    allocate(runs(1+3*n_signs*size(atoms)), new(3,natoms))
    call make_directory(trim(top), .false.)
    n_runs = 1
    runs(1) = 'ref'
    call make_run(pos)
    do i = 1, size(atoms)
       do j = 1, 3
          do s = 1, n_signs
             step = bec_delta*dist_conv   ! in the units of the file
             if(s==2) step = -step
             if(flag_fractional_atomic_coords) step = step/cell(j,j)
             new = pos
             new(j,atoms(i)) = new(j,atoms(i)) + step
             n_runs = n_runs + 1
             write(runs(n_runs),'("a",i0.4,"_",a1,"_",a1)') atoms(i), axis(j), tag(s)
             call make_run(new)
          end do
       end do
    end do
    ! The last step
    call write_structure(trim(top)//'/'//trim(coord_name), cell, pos, species, move)
    call write_text(trim(top)//'/Conquest_input', text(1:n_text), coord_name, 'bec', runs)
    do k = 1, n_ion
       call copy_to_runs(trim(ion(k)))
    end do
    write(*,fmt='(4x,"Displacement: ",f10.5," bohr; atoms moved: ",i6," of ",i6)') bec_delta, size(atoms), natoms
    write(*,fmt='(4x,"Created ",i6," run directories in ",a)') n_runs, trim(top)
    write(*,fmt='(4x,"Next: run Conquest, then PostProcessCQ, in each of them (",a,"/ref and ",a,"/a*);")') &
         trim(top), trim(top)
    write(*,fmt='(4x,"when all have succeeded, run PostProcessCQ in ",a," itself for the Born effective charges")') &
         trim(top)
    return

  contains

    ! Directory, coordinates and input of run n_runs
    subroutine make_run(x)
      real(double), dimension(:,:), intent(in) :: x
      character(len=2*name_len) :: dir
      dir = trim(top)//'/'//trim(runs(n_runs))
      call make_directory(trim(dir), .false.)
      call write_structure(trim(dir)//'/'//trim(coord_name), cell, x, species, move)
      call write_text(trim(dir)//'/Conquest_input', text(1:n_text), coord_name, 'pol')
    end subroutine make_run

    ! One file into every run directory and the top one, at the same relative path
    subroutine copy_to_runs(filename)
      character(len=*), intent(in) :: filename
      character(len=:), allocatable :: content
      character(len=2*name_len) :: dir
      integer :: r
      call read_file(filename, content)
      do r = 0, n_runs
         dir = top
         if(r>0) dir = trim(top)//'/'//trim(runs(r))
         if(index(filename,'/')>0) call make_directory(trim(dir)//'/'// &
              filename(1:index(filename,'/',back=.true.)-1), .true.)
         call write_file(trim(dir)//'/'//filename, content)
      end do
    end subroutine copy_to_runs

  end subroutine process_displacements

  ! -----------------------------------------------------------
  ! Subroutine check_name
  ! -----------------------------------------------------------
  !
  ! Names go to the shell (mkdir) and into Conquest_input in quotation marks
  !
  subroutine check_name(what, name)

    use GenComms, only: cq_abort

    implicit none

    character(len=*), intent(in) :: what, name

    integer :: i

    if(len_trim(name)==0) call cq_abort("Process.Job dis: no name given for "//what)
    if(trim(name)=='.' .or. trim(name)=='..') call cq_abort("Process.Job dis: unusable name for "//what// &
         ": "//trim(name))
    do i = 1, len_trim(name)
       if(scan(name(i:i),"'"//'"`')>0 .or. iachar(name(i:i))<32) call cq_abort("Process.Job dis: quotation "// &
            "marks and control characters are not allowed in "//what//": "//trim(name))
    end do
    return
  end subroutine check_name

  ! -----------------------------------------------------------
  ! Subroutine read_structure
  ! -----------------------------------------------------------
  !
  ! The coordinate file as Conquest reads it, but in the units of the file and
  ! without wrapping into the cell, so that only one number changes
  !
  subroutine read_structure(filename, cell, natoms, pos, species, move)

    use numbers
    use input_module, only: io_assign, io_close
    use species_module, only: n_species
    use GenComms, only: cq_abort

    implicit none

    character(len=*), intent(in) :: filename
    real(double), dimension(3,3), intent(out) :: cell
    integer, intent(out) :: natoms
    real(double), allocatable, dimension(:,:), intent(out) :: pos
    integer, allocatable, dimension(:), intent(out) :: species
    logical, allocatable, dimension(:,:), intent(out) :: move

    integer :: lun, ios, i, j

    call io_assign(lun)
    open(unit=lun, file=filename, status='old', action='read', iostat=ios)
    if(ios/=0) call cq_abort("Process.Job dis: cannot open the coordinates (IO.Coordinates) "//filename)
    do i = 1, 3
       read(lun,*,iostat=ios) cell(:,i)
       if(ios/=0) call cq_abort("Process.Job dis: cannot read the cell in "//filename)
    end do
    if(.not.all(abs(cell)<=huge(one))) call cq_abort("Process.Job dis: cell not finite in "//filename)
    do i = 1, 3
       do j = 1, 3
          if(i/=j .and. abs(cell(j,i))>1.0e-8_double) call cq_abort("Process.Job dis: the cell is not "// &
               "orthorhombic in "//filename)
       end do
       if(.not.(cell(i,i)>zero)) call cq_abort("Process.Job dis: cell lengths must be positive in "//filename)
    end do
    read(lun,*,iostat=ios) natoms
    if(ios/=0 .or. natoms<1) call cq_abort("Process.Job dis: cannot read the number of atoms in "//filename)
    allocate(pos(3,natoms), species(natoms), move(3,natoms))
    do i = 1, natoms
       read(lun,*,iostat=ios) pos(:,i), species(i), move(:,i)
       if(ios/=0) call cq_abort("Process.Job dis: cannot read an atom in "//filename//": ", i)
       if(.not.all(abs(pos(:,i))<=huge(one)) .or. species(i)<1 .or. species(i)>n_species) &
            call cq_abort("Process.Job dis: bad position or species in "//filename//", atom ", i)
    end do
    call io_close(lun)
    return
  end subroutine read_structure

  subroutine write_structure(filename, cell, pos, species, move)

    use input_module, only: io_close

    implicit none

    character(len=*), intent(in) :: filename
    real(double), dimension(3,3), intent(in) :: cell
    real(double), dimension(:,:), intent(in) :: pos
    integer, dimension(:), intent(in) :: species
    logical, dimension(:,:), intent(in) :: move

    integer :: lun, i

    call open_new(lun, filename)
    do i = 1, 3
       write(lun,'(3f24.14)') cell(:,i)
    end do
    write(lun,'(i8)') size(species)
    do i = 1, size(species)
       write(lun,'(3f24.14,i5,3l3)') pos(:,i), species(i), move(:,i)
    end do
    call io_close(lun)
    return
  end subroutine write_structure

  ! -----------------------------------------------------------
  ! Subroutine read_text
  ! -----------------------------------------------------------
  !
  ! Conquest_input without the keywords and blocks that are set for the new
  ! runs, whatever their spelling: lines are split and labels compared by the
  ! routines that read the input
  !
  subroutine read_text(text, n)

    use input_module, only: io_assign, io_close, fdf_parse, line, first, last, ntokens, leqi
    use GenComms, only: cq_abort

    implicit none

    character(len=line_len), allocatable, dimension(:), intent(out) :: text
    integer, intent(out) :: n

    character(len=30), dimension(7), parameter :: keys = (/ character(len=30) :: 'IO.Coordinates', &
         'Process.Coordinates', 'Process.Job', 'Process.BerryDirection', 'Process.BECDelta', &
         'Process.BECDirectory', 'Process.BECOneSided' /)
    character(len=30), dimension(2), parameter :: blocks = (/ character(len=30) :: 'Process.PolarisationRuns', &
         'Process.BECAtoms' /)
    character(len=line_len) :: buffer
    integer :: lun, ios, pass
    logical :: skip

    do pass = 1, 2
       call io_assign(lun)
       open(unit=lun, file='Conquest_input', status='old', action='read', iostat=ios)
       if(ios/=0) call cq_abort("Process.Job dis: cannot open Conquest_input")
       n = 0
       skip = .false.
       do
          read(lun,'(a)',iostat=ios) buffer
          if(ios/=0) exit
          line = buffer(1:len(line))
          call fdf_parse
          if(ntokens>0) then
             if(skip) then
                if(leqi(line(first(1):last(1)),'%endblock')) skip = .false.
                cycle
             end if
             if(leqi(line(first(1):last(1)),'%block') .and. ntokens>1) then
                skip = matches(2, blocks)
                if(skip) cycle
             end if
             if(matches(1, keys)) cycle
          else if(skip) then
             cycle
          end if
          n = n + 1
          if(pass==2) text(n) = buffer
       end do
       call io_close(lun)
       if(skip) call cq_abort("Process.Job dis: a block is not closed in Conquest_input")
       if(pass==1) allocate(text(n))
    end do
    return

  contains

    logical function matches(i, labels)
      use input_module, only: labeleq
      integer, intent(in) :: i
      character(len=*), dimension(:), intent(in) :: labels
      integer :: k
      matches = .false.
      if(last(i)-first(i)+1>80) return   ! longer than any label (and than the buffer of labeleq)
      do k = 1, size(labels)
         if(labeleq(trim(labels(k)), line(first(i):last(i)))) matches = .true.
      end do
    end function matches

  end subroutine read_text

  ! Conquest_input of one run (job pol) or of the last step (job bec, with the list of runs)
  subroutine write_text(filename, text, coord_name, job, runs)

    use input_module, only: io_close

    implicit none

    character(len=*), intent(in) :: filename, coord_name, job
    character(len=*), dimension(:), intent(in) :: text
    character(len=*), dimension(:), intent(in), optional :: runs

    integer :: lun, i

    call open_new(lun, filename)
    do i = 1, size(text)
       write(lun,'(a)') trim(text(i))
    end do
    write(lun,'(/a)') '# Set by PostProcessCQ (Process.Job dis)'
    write(lun,'(a)') 'IO.Coordinates "'//trim(coord_name)//'"'
    write(lun,'(a)') 'Process.Job '//job
    write(lun,'(a)') 'Process.BerryDirection 0'
    if(present(runs)) then
       write(lun,'(a)') '%block Process.PolarisationRuns'
       do i = 1, size(runs)
          write(lun,'(a)') trim(runs(i))
       end do
       write(lun,'(a)') '%endblock Process.PolarisationRuns'
    end if
    call io_close(lun)
    return
  end subroutine write_text

  ! -----------------------------------------------------------
  ! Files and directories
  ! -----------------------------------------------------------

  ! Without parents the directory must be new: nothing is ever overwritten
  subroutine make_directory(dir, parents)

    use GenComms, only: cq_abort

    implicit none

    character(len=*), intent(in) :: dir
    logical, intent(in) :: parents

    integer :: es, cs
    character(len=12) :: command

    command = 'mkdir -- '
    if(parents) command = 'mkdir -p -- '
    es = 0
    cs = 0
    call execute_command_line(trim(command)//" '"//dir//"'", exitstat=es, cmdstat=cs)
    if(es/=0 .or. cs/=0) call cq_abort("Process.Job dis: cannot create the directory "//dir// &
         " (if it exists, remove it or choose another Process.BECDirectory)")
    return
  end subroutine make_directory

  subroutine open_new(lun, filename)

    use input_module, only: io_assign
    use GenComms, only: cq_abort

    implicit none

    integer, intent(out) :: lun
    character(len=*), intent(in) :: filename

    integer :: ios

    call io_assign(lun)
    open(unit=lun, file=filename, status='new', action='write', iostat=ios)
    if(ios/=0) call cq_abort("Process.Job dis: cannot create the file "//filename)
    return
  end subroutine open_new

  subroutine read_file(filename, content)

    use input_module, only: io_assign, io_close
    use GenComms, only: cq_abort

    implicit none

    character(len=*), intent(in) :: filename
    character(len=:), allocatable, intent(out) :: content

    integer :: lun, ios, n

    call io_assign(lun)
    open(unit=lun, file=filename, status='old', action='read', access='stream', form='unformatted', iostat=ios)
    if(ios/=0) call cq_abort("Process.Job dis: cannot open "//filename)
    inquire(unit=lun, size=n)
    if(n<0) call cq_abort("Process.Job dis: cannot find the size of "//filename)
    allocate(character(len=n) :: content)
    read(lun,iostat=ios) content
    if(ios/=0) call cq_abort("Process.Job dis: cannot read "//filename)
    call io_close(lun)
    return
  end subroutine read_file

  subroutine write_file(filename, content)

    use input_module, only: io_assign, io_close
    use GenComms, only: cq_abort

    implicit none

    character(len=*), intent(in) :: filename, content

    integer :: lun, ios

    call io_assign(lun)
    open(unit=lun, file=filename, status='new', action='write', access='stream', form='unformatted', iostat=ios)
    if(ios==0) write(lun,iostat=ios) content
    if(ios/=0) call cq_abort("Process.Job dis: cannot write "//filename)
    call io_close(lun)
    return
  end subroutine write_file

end module displace
