!  This file is part of molsph2cart.
!
! molsph2cart is free software: you can redistribute it and/or modify it
! under the terms of the GNU General Public License as published by the Free Software Foundation,
! either version 3 of the License, or (at your option) any later version.
!
! molsph2cart is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
! without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
! See the GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License along with molsph2cart.
! If not, see <https://www.gnu.org/licenses/>.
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
  use basis,  only: maxshell, l_labels, molden_sph_labels, molden_cart_labels
  implicit none

  integer,              parameter  :: len_label=10
  character(len=19),    parameter  :: label_fmt='(A2,1x,I2,A5)'

  integer                          :: mo_iprint=2 ! output verbosity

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
     real(dp),         allocatable :: exp(:,:,:)    ! exponents alpha in exp(-alpha r^2) (function, ang momentum, species)
     real(dp),         allocatable :: weight(:,:,:) ! contraction weights (function, ang momentum, species)
     ! Molecular Orbitals (MO)
     integer                       :: num_mo         ! number of molecular orbitals
     real(dp),         allocatable :: occ(:)         ! occupancy of molecular orbitals
     real(dp),         allocatable :: eng(:)         ! energy of molecular orbitals
     real(dp),         allocatable :: coeffs(:,:)    ! coefficients of molecular orbitals (basis, orbital) for (normalised) GTOs
     ! Norm of un-normalised GTO
     logical                       :: have_norm=.false.
     real(dp),         allocatable :: norm(:)       ! norm(i) = S_unnorm(i,i)
     ! Labels for atomic orbitals (AOs)
     logical                       :: have_labels=.false.
     character(len_label),allocatable :: ao_labels(:)
  end type mo_data

  character(2), parameter :: sph_labels(3)=['5D','7F','9G']
  character(3), parameter :: cart_labels(2)=['10F','15G']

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
    use basis,  only: get_nsubshells, count_basis
    implicit none

    character(len=*), intent(in)  :: filename
    type(mo_data),    intent(out) :: data

    character(len=100) :: line,line2
    character(len=100), allocatable :: header(:)

    character(len=2) :: sp

    integer :: lineno,lineno2,indx(1),start,end
    integer :: unit,i,iangmom,ierr,iatom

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
    if (lineno2==0) call abort('Error in mo_molden_read: Missing GTO header')

    start=lineno+1 ; end=lineno2-1
    data%natoms=size(header(start:end))

    allocate(data%species(data%natoms),data%atom_mass(data%natoms),data%cart_pos(3,data%natoms),stat=ierr)
    if (ierr/=0) call abort('Error in mo_molden_read: Failed to allocate molecular data')

    print '(A36,":",T40,A)', 'Reading molecular orbitals from file',trim(filename)
    print '(A15,":",T40,I5/)', 'Number of atoms',data%natoms
    if (mo_iprint>=2) then
       print '(T22,A20)', 'Atomic contents (AU)'
       print '(A5,2x,A7,3x,A4,18x,A8)','iatom','species','mass','position'
    end if
    do i=1,data%natoms
       read(header(start-1+i),*) sp, iatom, data%atom_mass(i),&
            data%cart_pos(:,i)
       ! Ensure species is properly formatted with uppercase first and then lowercase
       sp(1:1) = uppercase(sp(1:1))
       sp(2:2) = lowercase(sp(2:2))
       data%species(i) = sp
       if (mo_iprint>=2) then
          sp = data%species(i)
          print '(I5,5x,A2,4x,F5.2,3F14.8)', iatom, data%species(i), data%atom_mass(i), data%cart_pos(:,i)
       end if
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

    ! Count basis functions specified in Molden file
    data%nbasis=count_basis(data%nshell,data%is_cart)
    if (mo_iprint>=2) print '(A,I5)', 'Number of basis functions: ', data%nbasis

    ! Finished with the header
    deallocate(header,stat=ierr)
    if (ierr/=0) call abort('Error in mo_molden_read: Failed to deallocate header')

    ! Write out some information that we have so far on the basis
    if (mo_iprint>=2) then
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
    end if

    ! Skip past molecular orbital header
    read(unit,*) line

    ! Finally read molecular orbitals coefficients, occupancies and energies etc.
    call read_mo

    ! Initialise the labels for the molecular orbitals
    call mo_set_ao_labels(data)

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

  subroutine mo_set_ao_labels(data)
    !============================================================!
    ! Sets the atomic orbital labels for the full current basis. !
    !------------------------------------------------------------!
    ! Arguments                                                  !
    ! data (inout) :: molecular orbital data                     !
    !------------------------------------------------------------!
    ! Necessary conditions                                       !
    ! Most of the mo_data should already be initialised.         !
    ! In particular, everything up to read_gto in mo_molden_read !
    ! should be set along with data%nbasis.                      !
    !============================================================!
    use basis,only: get_nsubshells
    implicit none
    type(mo_data), intent(inout) :: data
    integer :: ierr,iatom,iangmom,ish,isubsh,nsh,n

    character(len=len_label) :: label
    character(len=8)         :: ao
    if (data%have_labels) call abort('Error in mo_set_ao_labels: Labels are already initialised.')
    allocate(data%ao_labels(data%nbasis), stat=ierr)
    if (ierr/=0) call abort('Error in mo_set_ao_labels: Failed to allocate labels.')

    n=1
    do iatom=1,data%natoms
       do iangmom=1,maxshell
          ! If empty shell skip
          nsh=data%nshell(iangmom,iatom)
          if (nsh==0) cycle
          do ish=1,nsh
             do isubsh=1,get_nsubshells(iangmom-1,data%is_cart)
                label(1:len_label)=''
                if (data%is_cart) then
                   ao=trim(molden_cart_labels(isubsh,iangmom))
                else
                   ao=trim(molden_sph_labels(isubsh,iangmom))
                end if
                write(label(:),label_fmt) trim(data%species(iatom)), iatom, trim(ao)
                data%ao_labels(n)=label
                n=n+1
             end do
          end do
       end do
    end do

    data%have_labels=.true.
  end subroutine mo_set_ao_labels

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
       write(unit,'(A5,/,A5)') '[10F]','[15G]'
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

  subroutine mo_deallocate(data)
    !============================================================!
    ! Uninitialises the data currently stored within the mo_data !
    ! derived type and releases memory used by any arrays.       !
    !------------------------------------------------------------!
    ! Arguments                                                  !
    ! data(in)     :: the molden data                            !
    !============================================================!
    implicit none
    type(mo_data), intent(inout) :: data

    integer :: ierr

    if (allocated(data%species)) then
       deallocate(data%species,stat=ierr)
       if (ierr/=0) call abort('Error in mo_deallocate: Failed to deallocate species in mo_data')
    end if
    if (allocated(data%atom_mass)) then
       deallocate(data%atom_mass,stat=ierr)
       if (ierr/=0) call abort('Error in mo_deallocate: Failed to deallocate atom_mass in mo_data')
    end if
    if (allocated(data%cart_pos)) then
       deallocate(data%cart_pos,stat=ierr)
       if (ierr/=0) call abort('Error in mo_deallocate: Failed to deallocate cart_pos in mo_data')
    end if
    if (allocated(data%nshell)) then
       deallocate(data%nshell,stat=ierr)
       if (ierr/=0) call abort('Error in mo_deallocate: Failed to deallocate nshell in mo_data')
    end if
    if (allocated(data%exp)) then
       deallocate(data%exp,stat=ierr)
       if (ierr/=0) call abort('Error in mo_deallocate: Failed to deallocate exp in mo_data')
    end if
    if (allocated(data%weight)) then
       deallocate(data%weight,stat=ierr)
       if (ierr/=0) call abort('Error in mo_deallocate: Failed to deallocate weight in mo_data')
    end if
    if (allocated(data%occ)) then
       deallocate(data%occ,stat=ierr)
       if (ierr/=0) call abort('Error in mo_deallocate: Failed to deallocate occ in mo_data')
    end if
    if (allocated(data%eng)) then
       deallocate(data%eng,stat=ierr)
       if (ierr/=0) call abort('Error in mo_deallocate: Failed to deallocate eng in mo_data')
    end if
    if (allocated(data%coeffs)) then
       deallocate(data%coeffs,stat=ierr)
       if (ierr/=0) call abort('Error in mo_deallocate: Failed to deallocate coeffs in mo_data')
    end if
    if (allocated(data%ao_labels)) then
       deallocate(data%ao_labels,stat=ierr)
       if (ierr/=0) call abort('Error in mo_deallocate: Failed to deallocate ao_labels in mo_data')
    end if

    ! NORMALISATION 30/10/2025
    if (allocated(data%norm)) then
       deallocate(data%norm,stat=ierr)
       if (ierr/=0) call abort('Error in mo_deallocate: Failed to deallocate norm')
    end if

    data%natoms=0
    data%is_cart=.false.
    data%nmax=0
    data%nbasis=0
    data%num_mo=0
    data%have_labels=.false.
    data%have_norm=.false. ! NORMALISATION 30/10/2025
  end subroutine mo_deallocate

  subroutine mo_copy(modata_1,modata_2)
    !============================================================!
    ! This routine copies the data stored within modata_1 into   !
    ! modata_2. Note that the if there is any data initially     !
    ! stored in modata_2, it will be lost!                       !
    !------------------------------------------------------------!
    ! Arguments                                                  !
    ! Kinda obvious...                                           !
    !------------------------------------------------------------!
    ! Necessary conditions                                       !
    ! modata_1 must be initialised with valid MO data.           !
    !============================================================!
    implicit none
    type(mo_data), intent(in)    :: modata_1
    type(mo_data), intent(inout) :: modata_2

    integer :: ierr
    integer :: natoms

    call mo_deallocate(modata_2)

    modata_2%natoms=modata_1%natoms

    natoms=modata_2%natoms

    allocate(modata_2%species(natoms),modata_2%atom_mass(natoms),stat=ierr)
    if (ierr/=0) call abort('Error in mo_copy: Failed to allocate atom information.')
    allocate(modata_2%cart_pos(3,natoms),stat=ierr)
    if (ierr/=0) call abort('Error in mo_copy: Failed to allocate atom postions.')
    modata_2%species=modata_1%species
    modata_2%atom_mass=modata_1%atom_mass
    modata_2%cart_pos=modata_1%cart_pos

    modata_2%is_cart=modata_1%is_cart
    modata_2%nmax=modata_1%nmax
    modata_2%nbasis=modata_1%nbasis

    allocate(modata_2%nshell(maxshell,natoms),stat=ierr)
    if (ierr/=0) call abort('Error in mo_copy: Failed to allocate nshell.')
    allocate(modata_2%exp(modata_2%nmax,maxshell,natoms),stat=ierr)
    if (ierr/=0) call abort('Error in mo_copy: Failed to allocate exponents.')
    allocate(modata_2%weight(modata_2%nmax,maxshell,natoms),stat=ierr)
    if (ierr/=0) call abort('Error in mo_copy: Failed to allocate weights.')

    modata_2%nshell=modata_1%nshell
    modata_2%exp=modata_1%exp
    modata_2%weight=modata_1%weight

    modata_2%num_mo=modata_1%num_mo
    allocate(modata_2%occ(modata_2%num_mo),stat=ierr)
    if (ierr/=0) call abort('Error in mo_copy: Failed to allocate occupancies.')
    allocate(modata_2%eng(modata_2%num_mo),stat=ierr)
    if (ierr/=0) call abort('Error in mo_copy: Failed to allocate energies.')
    allocate(modata_2%coeffs(modata_2%nbasis,modata_2%num_mo),stat=ierr)
    if (ierr/=0) call abort('Error in mo_copy: Failed to allocate MO coefficients.')

    modata_2%occ=modata_1%occ
    modata_2%eng=modata_1%eng
    modata_2%coeffs=modata_1%coeffs

    modata_2%have_labels=modata_1%have_labels
    if (modata_1%have_labels) then
       allocate(modata_2%ao_labels(modata_2%nbasis),stat=ierr)
       if (ierr/=0) call abort('Error in mo_copy: Failed to allocate MO labels.')
       modata_2%ao_labels=modata_1%ao_labels
    end if

    ! NORMALISATION 30/10/2025
    if (modata_1%have_norm) then
       allocate(modata_2%norm(modata_2%nbasis),stat=ierr)
       if (ierr/=0) call abort('Error in mo_copy: Failed to allocate norm.')
       modata_2%norm=modata_1%norm
    end if
  end subroutine mo_copy

  subroutine mo2cart(data,overlp_diag,analytic)
    !============================================================!
    ! Transforms the coefficients of the molecular orbitals from !
    ! a spherical to Carteisian GTO set. If the data is already  !
    ! in Cartesian format, then nothing occurs.                  !
    !                                                            !
    ! If analytic is false, then the inverse transform matrices  !
    ! from spherical to Cartesian will be performed by finding   !
    ! the Moore-Penrose (pseudo)inverse via singular value       !
    ! decomposition (SVD) of the original Cartesian to spherical !
    ! matrices.                                                  !
    !                                                            !
    ! The transformations currently used yield coefficients      !
    ! for un-normalised Cartesian GTOs. Thus, they are           !
    ! renormalised using sqrt of the diagonal of the provided    !
    ! overlap matrix, i.e. the norm.                             !
    !------------------------------------------------------------!
    ! Arguments                                                  !
    ! data(inout)  :: the molden data                            !
    ! overlp_diag(in) :: diagonal of overlp matrix for           !
    !                    un-normalised GTOs,                     !
    ! analytic(in) :: use analytic form of transformation        !
    !                 matrices (default true)                    !
    !------------------------------------------------------------!
    ! Necessary conditions                                       !
    ! data must be initialised with valid MO data in coeffs      !
    ! overlp_diag must have same shape as number of GTOs         !
    ! in transformed basis                                       !
    !============================================================!
    use common,only: stderr
    use basis, only: get_nsubshells, count_basis
    implicit none
    type(mo_data),     intent(inout) :: data
    real(dp),          intent(in)    :: overlp_diag(:)
    logical, optional, intent(in)    :: analytic

    type(mo_data) :: sphdata
    logical :: l_analytic
    integer :: iatom,iangmom,imo,ierr

    if (data%is_cart) return ! already Cartesian

    l_analytic=.true.
    if (present(analytic))l_analytic=analytic

    ! Make a copy of the original data
    call mo_copy(data, sphdata)

    ! We don't need to deallocate everything in original. Just molecular orbital related coefficients and labels and some basis set stuff.
    data%is_cart=.true.

    if (allocated(data%norm)) then
       deallocate(data%norm,stat=ierr)
       if (ierr/=0) call abort('mo2cart: Failed to deallocate data%norm')
       data%have_norm=.false.
    end if

    ! Count basis functions for Cartesian basis
    data%nbasis=count_basis(data%nshell,data%is_cart)
    if (mo_iprint>=2) print '(A,I5)', 'Number of Cartesian basis functions: ', data%nbasis

    deallocate(data%coeffs,data%ao_labels,stat=ierr)
    if (ierr/=0) call abort('Error in mo2cart: Failed to deallocate existing data')

    ! Get new labels
    data%have_labels=.false.
    call mo_set_ao_labels(data)

    ! Store norm=S_unnorm(ii) where S_unnorm is overlap for unnormalised GTOs NORMALISATION 30/10/2025
    if (size(overlp_diag)/=data%nbasis) then
       write(stderr,*) 'mo2cart: ERROR Overlap has wrong dimensions for basis size'
       write(stderr,*) 'Expected size (nbasis)=',data%nbasis,' have=',size(overlp_diag)
       call abort('mo2cart: Wrong overlap size.')
    end if
    allocate(data%norm(data%nbasis),stat=ierr)
    if (ierr/=0) call abort('mo2cart: Failed to deallocate data%norm')
    data%norm=overlp_diag

    allocate(data%coeffs(data%nbasis,data%num_mo),stat=ierr)
    if (ierr/=0) call abort('Error in mo2cart: Failed to allocate new coefficients')

    do imo=1,data%num_mo
       ! Transform the current orbital: NB: This gives the coefficients for an expansion using un-normalised GTOs
       call trans_cur_mo_unnorm ! Transforms data%coeffs(:,imo)

       ! NORMALISATION 30/10/2025
       ! Multiply by the square root of the overlap diagonals, i.e. the norm to get the normalised orbitals.
       data%coeffs(:,imo) = data%coeffs(:,imo) * sqrt(data%norm)
    end do

    ! Deallocate old data
    call mo_deallocate(sphdata)

  contains

    subroutine trans_cur_mo_unnorm
      use basis, only: cart2sph !, sph2cart !(not reliable)
      use linalg,only: print_mat

      implicit none
      real(dp), allocatable :: Tmat(:,:)
      integer :: l,nsh,ish,ncart,nsph ! orbital angular momentum (shells) and magnetic quantum number (subshells)
      integer :: isph1,isph2,icart1,icart2
      integer :: stat
      integer :: i

      character(len(molden_sph_labels))   :: cur_sph_label
      character(len(molden_cart_labels))  :: cur_cart_label

      if (mo_iprint>=3) then
         print '(A,I3,A,I3)', 'Transforming molecular orbital ', imo, ' of ', data%num_mo
      end if

      isph1=1; icart1=1
      do iatom=1,data%natoms
         do iangmom=1,maxshell
            l=iangmom-1
            nsh=data%nshell(iangmom,iatom)
            if (nsh==0) cycle ! empty shell

            ncart=get_nsubshells(l,is_cart=.true.)
            nsph=get_nsubshells(l,is_cart=.false.)
            ! Allocate the transformation matrix for this angular momentum number
            ! call sph2cart(l,Tmat,analytic=l_analytic) ! 28/10/2025 Pseudoinverse shennanigans -  does not work
            call cart2sph(l,Tmat)

            do ish=1,nsh
               ! For this shell (angular momentum), there are a certain number of 'magnetic' subshells
               ! so have to actually get the slice.
               isph2 = isph1 + (nsph-1)
               icart2 = icart1 + (ncart-1)

               ! Transform orbitals - NB: This gives the coefficients for un-normalised GTOs.
               ! data%coeffs(icart1:icart2,imo) = matmul(Tmat,sphdata%coeffs(isph1:isph2,imo)) ! 28/10/2025 Pseudoinverse shennanigans -  does not work
               data%coeffs(icart1:icart2,imo) = matmul(sphdata%coeffs(isph1:isph2,imo),Tmat)

               ! DEBUG Slicing+Transformation
               if (mo_iprint>=3) then
                  print '(A,2(I2,1x),A,2(I2,1x))',&
                       'Transform sphericals(start,end)= ', isph1,isph2, ' to cartesians(start,end)= ',icart1,icart2
                  print '(A,I2,A,I1)', 'Spherical functions, iatom=',iatom,' l= ',l
                  do i=isph1,isph2
                     cur_sph_label = molden_sph_labels(i-isph1+1,iangmom)
                     print '("isph=",I2,3x,A3,5x,ES16.8)', i,cur_sph_label,sphdata%coeffs(i,imo)
                  end do
                  print *, 'Transformation matrix: '
                  call print_mat(Tmat)
                  print '(A,I2,A,I1)', 'Cartesian functions, iatom=',iatom,' l= ',l
                  do i=icart1,icart2
                     cur_cart_label = molden_cart_labels(i-icart1+1,iangmom)
                     print '("icart=",I2,2x,A5,5x,ES16.8)', i,cur_cart_label,data%coeffs(i,imo)
                  end do
                  print '(A)', ' '
               end if

               ! Increment orbital indices
               isph1 = isph2 + 1
               icart1 = icart2 + 1
            end do

            deallocate(Tmat,stat=stat)
            if (stat/=0) call abort('Error in trans_cur_mo_unnorm: Failed to allocate transformation matrix')
         end do ! iangmom
      end do ! iatom
    end subroutine trans_cur_mo_unnorm
  end subroutine mo2cart

  subroutine mo_write_basis_info(data,out_file)
    !============================================================!
    ! This routine writes some information about the GTO basis   !
    ! set to a file. Note the actual coefficients are not written!
    !------------------------------------------------------------!
    ! Arguments                                                  !
    ! data(inout)  :: the molden data                            !
    ! out_file(in) :: output file to write data                  !
    !------------------------------------------------------------!
    ! Necessary conditions                                       !
    ! data must be initialised with valid MO data.               !
    !============================================================!
    implicit none
    type(mo_data), intent(in) :: data
    integer,       intent(in) :: out_file

    integer          :: nsh
    integer          :: iatom, iangmom, ish

    ! Write number of atoms and molecular orbitals
    write(out_file,100) 'Number of atoms', data%natoms
    write(out_file,100) 'Number of MOs', data%num_mo
    write(out_file,100) 'Number of GTOs', data%nbasis
    write(out_file,'(A)') ''
100 format(A,": ",T25,I4)

    ! Write out atomic contents
    write(out_file,'(A)') 'ATOMS <iatom> <species> <coords in AU>'
    do iatom=1,data%natoms
       write(out_file,'(I5,5x,A2,4x,3F14.8)') iatom, data%species(iatom), data%cart_pos(:,iatom)
    end do
    write(out_file,'(A,/)') 'END_ATOMS'

    ! Write information about the number of GTOs and shells so we can determine the basis size.
    write(out_file,'(A)') 'NGTOS <iatom> <species> <ang. momentum label> <nfunctions>'
    do iatom=1,data%natoms
       do iangmom=1,maxshell
          nsh = data%nshell(iangmom,iatom)
          if (nsh==0) cycle ! Empty shell
          write(out_file,'(I5,4x,A2,1x,A1,3x,I5)') iatom, data%species(iatom),l_labels(iangmom:iangmom),nsh
       end do
    end do
    write(out_file,'(A,/)') 'END_NGTOS'

    ! Write information about contraction coefficients for each Gaussian
    write(out_file,'(A)') 'GTO <iatom> <species> followed by <ang. momentum label> <exp> <contraction coeff>'
    do iatom=1,data%natoms
       write(out_file,'(I5,3x,A2)') iatom, data%species(iatom)
       do iangmom=1,maxshell
          do ish=1,data%nshell(iangmom,iatom)
             write(out_file,'(1x,A1,I5,1x,F6.2,/,F20.10,1x,F20.10)') l_labels(iangmom:iangmom), 1, 1.0_dp,&
                  data%exp(ish,iangmom,iatom),data%weight(ish,iangmom,iatom)
          end do
       end do
       write(out_file,'(A)') ''
    end do
    write(out_file,'(A,/)') 'END_GTO'
  end subroutine mo_write_basis_info

  subroutine mo_get_ao_ordering(data,srcorder,outorder,ao_indx)
    !============================================================!
    ! Wrapper to basis.get_ao_indx                               !
    ! See documentation of that routine                          !
    !------------------------------------------------------------!
    ! Arguments                                                  !
    ! data(in)     :: the molden data                            !
    ! srcorder(in) :: input GTO ordering in data                 !
    ! outorder(in) :: desired output GTO ordering                !
    !------------------------------------------------------------!
    ! Necessary conditions                                       !
    ! data must be initialised with valid MO data.               !
    ! srcorder and outorder must have the same shape             !
    !============================================================!
    use common, only: get_sort_index
    use basis,  only: get_nsubshells, get_ao_indx

    implicit none
    type(mo_data), intent(in)               :: data
    character(len=*), intent(in)            :: srcorder(:,:)
    character(len=*), intent(in)            :: outorder(:,:)
    integer,       intent(out), allocatable :: ao_indx(:)

    integer                     :: ierr

    if (.not. all(shape(srcorder)==shape(outorder))) then
       call abort('mo_get_ao_ordering: srcorder and outorder do not have the same shape.')
    end if

    allocate(ao_indx(data%nbasis),stat=ierr)
    if(ierr/=0) call abort('mo_get_ao_ordering: Failed to allocate ao_indx')

    call get_ao_indx(data%nshell,srcorder,outorder,data%nbasis,ao_indx,data%is_cart)

  end subroutine mo_get_ao_ordering

end module mo
