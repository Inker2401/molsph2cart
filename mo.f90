!=============================================================!
!           M O L E C U L A R      O R B I T A L S            !
! This module handles the reading and processing of molecular !
! orbital data written in a Gaussian-type orbitals basis set  !
! (GTOs) either in Cartesian or spherical Gaussians.          !
! At present, the data can be written either in a MOLDEN      !
! or GAMESS format.                                           !
!                                                             !
! The internal ordering of GTO orbitals follows that of       !
! of MOLDEN files, particularly the ordering of subshells     !
! for a given orbital angular momentum which can be found at: !
! https://www.theochem.ru.nl/molden/molden_format.html        !
!-------------------------------------------------------------!
!              Author: Visagan Ravindran                      !
!=============================================================!
module mo
  use common, only: dp, abort
  implicit none

  integer,           parameter, private    :: len_label=17
  character(len=19), parameter, private    :: label_fmt='(I5,2x,A2,1x,I2,A5)'

  type mo_data
     ! Atomic Data
     integer                       :: natoms        ! number of atoms
     character(len=2), allocatable :: species(:)    ! species for each atom
     real(kind=dp),    allocatable :: atom_mass(:)  ! atomic mass
     real(kind=dp),    allocatable :: cart_pos(:,:) ! Cartesian positions (AU)
     ! GTO Data
     logical                       :: is_cart       ! Using Cartesian Gaussians
     integer                       :: nmax          ! Max number of shells across atoms
     integer                       :: nbasis        ! Total number of basis fuctions (overlap dimension)
     integer,          allocatable :: nshell(:,:)   ! Number of each shell for each atom
     real(dp),         allocatable :: exp(:,:,:)    ! exponents alpha in exp(-alpha r^2) (function, shell, species)
     real(dp),         allocatable :: weight(:,:,:) ! contraction weights (function, shell, species)
     ! Molecular Orbitals (MO)
     integer                       :: num_mo         ! number of molecular orbitals
     real(dp),         allocatable :: occ(:)         ! occupancy of molecular orbitals
     real(dp),         allocatable :: eng(:)         ! energy of molecular orbitals
     real(dp),         allocatable :: coeffs(:,:)    ! molecular orbitals (basis, orbital)
     ! Labels for molecular orbitals
     logical                       :: have_labels=.false.
     character(len_label),allocatable :: mo_labels(:)
  end type mo_data

  ! Supported angular momentum channels
  character(4), parameter :: l_labels='spdf'
  integer,      parameter :: maxshell=len(l_labels)
  character(2), parameter :: sph_labels(3)=['5D','7F','9G']
  character(3), parameter :: cart_labels(2)=['10F','15G']

  ! Basis set subshell labels
  ! NB: maxshell starts from 1 but usual formulas start from l=0
  integer,         parameter, private :: nmaxsph=2*maxshell-1
  integer,         parameter, private :: nmaxcar=maxshell*(maxshell+1)/2
  character(len=3),parameter, private :: blk3='   '
  character(len=5),parameter, private :: blank5='     '

  character(len=len(blk3)), parameter :: molden_sph_labels(nmaxsph,maxshell) = reshape([&
    's  ', blk3, blk3, blk3, blk3, blk3, blk3,&
    'p+1', 'p-1', 'p+0', blk3, blk3, blk3, blk3,&
    'd+0', 'd+1', 'd-1', 'd+2', 'd-2', blk3, blk3,&
    'f+0', 'f+1', 'f-1', 'f+2', 'f-2', 'f+3', 'f-3'&
    ], shape=[nmaxsph,maxshell])

  character(len=len(blank5)), parameter :: molden_cart_labels(nmaxcar,maxshell) = reshape([&
    'S    ', blank5, blank5, blank5, blank5, blank5, blank5, blank5, blank5, blank5,&
    'X    ', 'Y    ', 'Z    ', blank5, blank5, blank5, blank5, blank5, blank5, blank5,&
    'XX   ', 'YY   ', 'ZZ   ', 'XY   ', 'XZ   ', 'YZ   ', blank5, blank5, blank5, blank5,&
    'XXX  ', 'YYY  ', 'ZZZ  ', 'XYY  ', 'XXY  ', 'XXZ  ', 'XZZ  ', 'YZZ  ', 'YYZ  ', 'XYZ  '&
    ], shape=[nmaxcar,maxshell])

  character(len=len(blank5)), parameter :: gamess_cart_labels(nmaxcar,maxshell) = reshape([&
       'S    ', blank5, blank5, blank5, blank5, blank5, blank5, blank5, blank5, blank5,&
       'X    ', 'Y    ', 'Z    ', blank5, blank5, blank5, blank5, blank5, blank5, blank5,&
       'XX   ', 'YY   ', 'ZZ   ', 'XY   ', 'XZ   ', 'YZ   ', blank5, blank5, blank5, blank5,&
       'XXX  ', 'YYY  ', 'ZZZ  ', 'XXY  ', 'XXZ  ', 'XYY  ', 'YYZ  ', 'XZZ  ', 'YZZ  ', 'XYZ  '&
       ], shape=[nmaxcar,maxshell])

contains

  subroutine mo_molden_read(data,filename)
    !============================================================!
    ! This routine reads the data from a molden file, in         !
    ! particular the GTO basis set and the molecular orbitals    !
    ! represented in that basis.                                 !
    !                                                            !
    ! The ordering of the molecular orbitals is given by the     !
    ! hierachy [atom],[shell],[subshell]                         !
    ! In other words, if atom 1 has 2 p subshells,               !
    ! the px, py, pz orbitals will be given for the first,       !
    ! followed by the px, py, pz for the second.                 !
    ! More information can be found at:                          !
    ! https://www.theochem.ru.nl/molden/molden_format.html       !
    !------------------------------------------------------------!
    ! Arguments                                                  !
    ! data(out)    :: the molden data                            !
    ! filename(in) :: the file to read the molden from           !
    !============================================================!
    use, intrinsic :: iso_fortran_env, only : iostat_end

    use common, only: get_fileunit, lowercase, uppercase
    implicit none

    character(len=*), intent(in)  :: filename
    type(mo_data),    intent(out) :: data

    character(len=100) :: line,line2
    character(len=100), allocatable :: header(:)

    character(len=2) :: sp

    integer :: lineno,lineno2,indx(1),start,end
    integer :: unit,i,iangmom,ierr,iatom,mul

    call get_fileunit(unit)
    open(unit=unit,file=filename,action='READ',form='FORMATTED',iostat=ierr)
    if (ierr/=0) call abort('Failed to open molden file: '//trim(filename))

    ! Extract the header
    lineno=0
    line=''
    do
       read(unit,'(A)',iostat=ierr) line
       if (ierr==iostat_end) call abort('Error in mo_molden_read: Reached EOF but could not find molecular orbitals')
       if (index(trim(line),'[MO]')>0) exit
       lineno = lineno + 1
    end do

    allocate(header(lineno),stat=ierr)
    if (ierr/=0) call abort('Error in mo_molden_read: Failed to allocate header')

    rewind(unit,iostat=ierr)
    if (ierr/=0) call abort('Error in mo_molden_read: Failed to rewind file')

    do i=1,lineno
       read(unit,'(A)') line ; header(i)=trim(line)
    end do

    ! Read the atom data
    indx=findloc(header, '[Atoms] (AU)') ; lineno=indx(1)
    if (lineno==0) call abort('Error in mo_molden_read: Missing atoms')
    indx=findloc(header, '[GTO]') ; lineno2=indx(1)

    start=lineno+1 ; end=lineno2-1
    data%natoms=size(header(start:end))

    print '(A36,":",T40,A)', 'Reading molecular orbitals from file',trim(filename)
    print '(A15,":",T40,I5/)', 'Number of atoms',data%natoms
    print '(T22,A20)', 'Atomic contents (AU)'
    print '(A5,2x,A7,3x,A4,18x,A8)','iatom','species','mass','position'
    allocate(data%species(data%natoms),data%atom_mass(data%natoms),&
         data%cart_pos(3,data%natoms),stat=ierr)
    if (ierr/=0) call abort('Error in mo_molden_read: molecular data')
    do i=1,data%natoms
       read(header(start-1+i),*) data%species(i), iatom, data%atom_mass(i),&
            data%cart_pos(:,i)
       sp = data%species(i)
       print '(I5,5x,A2,4x,F5.2,3F14.8)', iatom, uppercase(sp(1:1))//lowercase(sp(2:2)), data%atom_mass(i),&
            data%cart_pos(:,i)
    end do

    ! Read GTO section
    indx=findloc(header, '[GTO]') ; lineno=indx(1)+1
    do i=lineno,size(header)
       ! Find end of header
       if (index(trim(header(i)),']')/=0) then
          lineno2=i-1
          exit
       end if
    end do
    call read_gto(header(lineno:lineno2))

    ! Determine if we have spherical or cartesian gaussians
    line=header(size(header)-2)
    line2=header(size(header)-1)
    if (any([(index(line,trim(sph_labels(i))) > 0, i=1,size(sph_labels))])) then
       data%is_cart=.false.
       print '(/,A)', 'Basis type: Spherical'
    else if (index(line,'6G')>0 .or. any([(index(line,trim(sph_labels(i))) > 0, i=1,size(cart_labels))])) then
       data%is_cart=.true.
       print '(/,A)', 'Basis type: Cartesian'
    else
       call abort('Error in mo_molden_read: Basis set appears to be neither cartesian or spherical...')
    end if

    ! Count basis functions
    data%nbasis=0
    do iatom=1,data%natoms
       do iangmom=1,maxshell
          ! Get the number of possible subshells for this l
          mul = get_nsubshells(iangmom-1,data%is_cart) ! since angmom starts from 1 rather than l=0
          data%nbasis = data%nbasis + mul * data%nshell(iangmom,iatom)
       end do
    end do
    print '(A,I5)', 'Number of basis functions: ', data%nbasis

    ! Finished with the header
    deallocate(header,stat=ierr)
    if (ierr/=0) call abort('Error in mo_molden_read: Failed to deallocate header')

    ! Write out some information that we have so far on the basis
    print '(/,T20,A)', 'Number of shells'
    write(*,'(A5,2x,A7,T30)',advance='no') 'iatom','species'
    do i=1,maxshell
       write(*,'(A5)',advance='no') l_labels(i:i)
    end do
    write(*,'(A)',advance='yes') ''

    do iatom=1,data%natoms
       sp = data%species(iatom)
       write(*,'(I5,5x,A2,T30)',advance='no') iatom, uppercase(sp(1:1))//lowercase(sp(2:2))
       do iangmom=1,maxshell
          write(*,'(I5)', advance='no') data%nshell(iangmom,iatom)
       end do
       write(*,'(A)',advance='yes') ''
    end do


    ! Skip past molecular orbital header
    read(unit,*) line

    ! Finally read molecular orbitals coefficients, occupancies and energies etc.
    call read_mo

    ! Initialise the labels for the molecular orbitals
    call mo_set_labels(data)

    close(unit)

  contains

    subroutine read_gto(header_gto)
      !============================================================!
      ! Reads the GTO section in the molden file.                  !
      !------------------------------------------------------------!
      ! Arguments                                                  !
      ! header_gto(in) :: lines in molden header for GTOs          !
      !------------------------------------------------------------!
      ! Necessary conditions                                       !
      ! Atom header should have been read and initialised          !
      !============================================================!
      use common, only: stderr
      implicit none
      character(len=*), intent(in) :: header_gto(:)

      integer :: iatom,isghost,nsp,ifunc,nprim,l
      real(dp):: con_coeff
      character :: sh, cur_sh

      allocate(data%nshell(maxshell,data%natoms),stat=ierr)
      if (ierr/=0) call abort('Error in mo_molden_read: Failed to allocate data%nshell')
      data%nshell = 0

      ! Determine maximum number of basis functions
      iatom=0
      do i=1,size(header_gto)
         ! Read block for the first orbital
         read(header_gto(i),'(A)') line
         if (len_trim(line)==0) cycle ! skip blank line
         line=adjustl(line)

         ! Check if we have a shell line or not
         if (scan(line(1:1),lowercase(l_labels))==0 .and. scan(line(1:1),uppercase(l_labels))==0) then

            read(line,*,iostat=ierr) nsp, isghost
            if (ierr==0) then
               iatom=iatom+1
               ! Check atoms are in correct order
               if (nsp/=iatom) then
                  write(stderr,*) 'ERROR: Basis functions do not match order of atoms'
                  write(stderr,*) 'Expected basis for atom=',iatom
                  write(stderr,*) 'Obtained basis for atom=',nsp
                  call abort('Error in mo_molden_read: Order of basis functions do not match atoms')
               end if
            end if
         else
            ! Have shell so read it in
            sh=lowercase(line(1:1))
            l=index(l_labels,sh)
            if (l<0) call abort('Error in mo_molden_read: Unknown/not implemented shell '//sh)
            data%nshell(l,iatom) = data%nshell(l,iatom) + 1
         end if
      end do

      ! Now read the exponents for real
      data%nmax=maxval(data%nshell)
      allocate(data%exp(data%nmax,maxshell,data%natoms),data%weight(data%nmax,maxshell,data%natoms),stat=ierr)
      if (ierr/=0) call abort('Error in mo_molden_read: Failed to allocate exponents.')

      iatom=0 ; ifunc=0 ; cur_sh=''
      do i=1,size(header_gto)
         ! Read block for the first orbital
         read(header_gto(i),'(A)') line
         if (len_trim(line)==0) cycle ! skip blank line
         line=adjustl(line)

         ! Check if we have a shell line or not
         if (scan(line(1:1),lowercase(l_labels))==0 .and. scan(line(1:1),uppercase(l_labels))==0) then

            read(line,*,iostat=ierr) iatom, isghost
            if (ierr/=0) then
               ! We have an exponent instead
               read(line,*,iostat=ierr) data%exp(ifunc,l,iatom), data%weight(ifunc,l,iatom)
               if (ierr/=0) call abort('Error in mo_molden_read: Badly formatted exponent: '//trim(line))
            end if
            ifunc=ifunc+1
         else
            ! Read shell
            read(line,*,iostat=ierr) sh, nprim, con_coeff
            if (ierr/=0) call abort('Error in mo_molden_read: Badly formatted shell: '//trim(line))
            if (nprim/=1) call abort('Error in mo_molden_read: Contracted basis not supported')
            sh=lowercase(sh)
            if (cur_sh/=sh) then
               ! New shell so reset counter
               ifunc = 1
               cur_sh=sh
            end if
            l=index(l_labels,sh)
         end if
      end do

      ! DEBUG Check shells read in correct order
      ! do iatom=1,data%natoms
      !    write(100,'(1x,2I2)')iatom,0
      !    do l=1,maxshell
      !       do ifunc=1,data%nshell(l,iatom)
      !          write(100,'(A1,I5,F6.2)') l_labels(l:l), 1, 1.00_dp
      !          write(100,'(2F20.10)') data%exp(ifunc,l,iatom), 1.00_dp
      !       end do
      !    end do
      ! end do
    end subroutine read_gto

    subroutine read_mo
      !============================================================!
      ! Reads the molecular orbital (MO) section in a molden file. !
      !------------------------------------------------------------!
      ! Necessary conditions                                       !
      ! Atom header and GTO sections should have been read and     !
      ! initialised via call to read_atom and read_gto.            !
      !============================================================!
      use common, only: stderr
      implicit none
      integer :: i,j, nbasis, nmo, nao
      real(dp):: coeff
      nbasis=data%nbasis
      nmo=data%nbasis

      data%num_mo=nmo
      allocate(data%coeffs(nbasis,nmo), data%occ(nbasis), data%eng(nbasis), stat=ierr)
      if (ierr/=0) call abort('Error in mo_molden_read: Failed to allocate molecular orbital data.')

      do i=1,nmo
         read(unit,*,err=101,end=102) line ! sym
         read(unit,*,err=101,end=102) line,data%eng(i)
         read(unit,*,err=101,end=102) line ! TODO spin
         read(unit,*,err=101,end=102) line,data%occ(i)
         do j=1,nbasis
            read(unit,*) nao, coeff
            data%coeffs(nao,i)=coeff
         end do
      end do

      return

101   continue
      write(stderr,*) 'Error reading molecular orbitals i= ',i
      call abort('Error in mo_molden_read: Failed to read molecular orbital data.')
102   continue
      call abort('Error in mo_molden_read: Reached EOF before reading all molecular orbital coefficients.')

    end subroutine read_mo
  end subroutine mo_molden_read

  subroutine mo_set_labels(data)
    !============================================================!
    ! Sets the molecular orbital (MO labels for the current set  !
    ! of MOs.                                                    !
    !------------------------------------------------------------!
    ! Arguments                                                  !
    ! data (inout) :: molecular orbital data                     !
    !------------------------------------------------------------!
    ! Necessary conditions                                       !
    ! Most of the mo_data should already be initialised.         !
    ! In particular, everything up to read_gto in mo_molden_read !
    ! should be set and data%num_mo should also be set.          !
    !============================================================!
    implicit none
    type(mo_data), intent(inout) :: data
    integer :: ierr,iatom,iangmom,ish,isubsh,nsh,n

    character(len=len_label) :: label

    if (data%have_labels) call abort('Error in mo_set_labels: Labels are already initialised.')
    allocate(data%mo_labels(data%num_mo), stat=ierr)
    if (ierr/=0) call abort('Error in mo_set_labels: Failed to allocate labels.')

    n=1
    do iatom=1,data%natoms
       do iangmom=1,maxshell
          ! If empty shell skip
          nsh=data%nshell(iangmom,iatom)
          if (nsh==0) cycle
          do ish=1,nsh
             do isubsh=1,get_nsubshells(iangmom-1,data%is_cart)
                label(1:len_label)=''
                write(label(:),label_fmt) n, trim(data%species(iatom)), iatom, trim(molden_sph_labels(isubsh,iangmom))
                data%mo_labels(n)=label
                n=n+1
             end do
          end do
       end do
    end do

    data%have_labels=.true.
  end subroutine mo_set_labels

  integer function get_nsubshells(l,is_cart)
    !============================================================!
    ! Gets the number of subshells for a given angular momentum  !
    !------------------------------------------------------------!
    ! Arguments                                                  !
    ! l (in) :: orbital angular momentum                         !
    ! is_cart (in) :: have Cartesian or spherical GTOs?          !
    !============================================================!
    implicit none
    integer,  intent(in) :: l
    logical,  intent(in) :: is_cart

    if (is_cart) then ! Cartesian GTOs
       get_nsubshells = (l+1)*(l+2)/2
    else ! Spherical GTOs
       get_nsubshells = 2*l+1
    end if
  end function get_nsubshells

  subroutine mo_molden_write(data, filename)
    !============================================================!
    ! This routine writes the molecular orbitals in a GTO basis  !
    ! in a molden file format.                                   !
    !                                                            !
    ! The ordering of the molecular orbitals is given by the     !
    ! hierachy [atom],[shell],[subshell]                         !
    ! In other words, if atom 1 has 2 p subshells,               !
    ! the px, py, pz orbitals will be given for the first,       !
    ! followed by the px, py, pz for the second.                 !
    ! More information can be found at:                          !
    ! https://www.theochem.ru.nl/molden/molden_format.html       !
    !------------------------------------------------------------!
    ! Arguments                                                  !
    ! data(in)     :: the molden data                            !
    ! filename(in) :: the file to read the molden from           !
    !------------------------------------------------------------!
    ! Necessary conditions                                       !
    ! data must be initialised with valid MO data.               !
    !============================================================!
    use common, only: get_fileunit
    implicit none
    type(mo_data),   intent(in) :: data
    character(len=*),intent(in) :: filename
    integer :: unit
    integer :: ierr

    integer :: iatom,iangmom,ish,imo,ibasis
    call get_fileunit(unit)
    open(unit=unit,file=trim(filename),action='WRITE',form='FORMATTED',status='REPLACE',iostat=ierr)
    if (ierr/=0) call abort('Error in mo_molden_write: Failed to open molden file')

    ! Write header
    write(unit,'(A)') '[Molden Format]'
    write(unit,'(A)') '[Atoms] (AU)'
    do iatom=1,data%natoms
       write(unit,'(A2,I5,I5,3(F20.10))') data%species(iatom),iatom,nint(data%atom_mass(iatom)),data%cart_pos(1:3,iatom)
    end do

    write(unit,'(A)') '[GTO]'
    do iatom=1,data%natoms
       write(unit,'(I5,2x,I1)') iatom, 0
       do iangmom=1,maxshell
          do ish=1,data%nshell(iangmom,iatom)
             write(unit,'(1x,A1,I5,1x,F6.2,/,F20.10,1x,F20.10)') l_labels(iangmom:iangmom), 1, 1.0_dp,&
                  data%exp(ish,iangmom,iatom),data%weight(ish,iangmom,iatom)
          end do
       end do
       write(unit,'(A)') ''
    end do

    if (data%is_cart) then
       write(unit,'(A4,/,A4)') '[10F]','[15G]'
    else
       write(unit,'(A4,/,A4)') '[5D]','[9G]'
    end if
    write(unit,'(A)') ' '

    write(unit,'(A)') '[MO]'
    do imo=1,data%num_mo
       write(unit,'(1x,"Sym=",1x,A)') 'A'
       write(unit,'(1x,"Ene=",1x,ES20.10)') data%eng(imo)
       write(unit,'(1x,"Spin=",1x,A)') 'Alpha'
       write(unit,'(1x,"Occup=",1x,ES20.10)') data%occ(imo)
       do ibasis=1,data%nbasis
          write(unit,'(I5,1x,ES20.10)') ibasis,data%coeffs(ibasis,imo)
       end do
    end do
    close(unit)

  end subroutine mo_molden_write

  ! TODO Need a deallocate routine for mo_data
  ! TODO Need a copy routine for mo_data
end module mo
