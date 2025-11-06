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
!==============================================================================!
!                           M O L S P H 2 C A R T                              !
! This program reads a Molden file containing molecular orbitals in a          !
! decontracted (decon) spherical Gaussian-type (SGTO) basis set                !
! and expressing them in a cartesian GTO basis.                                !
! The internal ordering of GTO subshells for a given orbital angular momentum  !
! uses the same ordering as MOLDEN files.                                      !
!                                                                              !
! TODO Currently, does not support spin polarised calculations                 !
! or contracted basis functions                                                !
!------------------------------------------------------------------------------!
!                        Author: Visagan Ravindran                             !
!==============================================================================!
program molsph2cart
  use common, only: max_filepath,abort,dp,get_fileunit
  use basis,  only: molden_cart_labels, gamess_cart_labels
  use mo,     only: mo_data, mo_molden_read, mo2cart, mo_write_basis_info,&
       mo_molden_write, mo_get_ao_ordering, mo_deallocate

  implicit none
  ! Write out debugging file for orbitals in same format as GAMESS output
  logical, parameter          :: debug_gamess=.false.
  ! Diagonal of overlap matrix for un-normalised GTOs (norm)
  real(dp), allocatable       :: overlp_diag(:)

  logical                     :: ppmode ! Pre-processing
  character(len=max_filepath) :: molden_file,ovlp_filename,filename
  type(mo_data)               :: current_data
  integer                     :: ierr

  ! Get command line arguments
  call get_args()

  ! Read Moldenfile
  call mo_molden_read(current_data,trim(adjustl(molden_file)))
  print '(A)', ' '

  if (ppmode) then ! Pre-processing mode 03/11/2025
     ! If pre-processing, simply write the spherical header which PySCF needs and stop.
     filename=trim(adjustl(molden_file))//'.pp'
     call write_pp_file(current_data,trim(filename))
     call mo_deallocate(current_data)
     print '(A)', ' Pre-processing file written. Halting program...'
     stop 0
  end if

  ! Read overlap for normalisation
  call read_overlpd_pyscf(ovlp_filename,current_data%nshell,overlp_diag)
  print '(A)', ' '

  ! Transform from spherical to Cartesian GTOs
  call mo2cart(current_data,overlp_diag)
  print '(A)', ' '

  deallocate(overlp_diag,stat=ierr)
  if (ierr/=0) call abort('molsph2cart: Failed to deallocate overlp_diag')

  ! Write a new Molden file containing Cartesian Gaussians
  filename=trim(adjustl(molden_file))//'.cart'
  print '(A)', 'Writing new Molden with Cartesian Gaussians to: '//trim(filename)
  call mo_molden_write(current_data,trim(filename))

  ! Write GAMESS output
  if (debug_gamess) then
     filename=trim(adjustl(molden_file))//'.gamess'
     print '(A)', 'Writing Cartesian GTOs in GAMESS format to: '//trim(filename)
     call write_gamess(current_data,trim(filename))
  end if

  ! Write HIPPO output
  filename=trim(adjustl(molden_file))//'.hippo'
  print '(A)', 'Writing Cartesian GTOs for use in HIPPO: '//trim(filename)
  call write_hippo(current_data,trim(filename))

  ! Write PySCF output
  filename=trim(adjustl(molden_file))//'.pyscf'
  print '(A)', 'Writing Cartesian GTOs for use in PySCF: '//trim(filename)
  call write_hippo(current_data,trim(filename),pyscf=.true.)

  call mo_deallocate(current_data)

contains

  subroutine get_args
    implicit none
    logical :: have_molden, have_ovlp, getval
    integer :: nargs,iarg,status
    character(max_filepath) :: arg

    nargs=command_argument_count()
    if (nargs==0) call print_help()

    molden_file=''; ovlp_filename=''; ppmode=.false.
    have_molden=.false.; have_ovlp=.false.; getval=.false.

    do iarg=1,nargs
       call get_command_argument(iarg,arg,status=status)
       if (getval) then
          ! Read overlap
          if (status==-1) call abort('Overlap filename truncted. Increase file_maxpath or use shorter path')
          ovlp_filename=trim(adjustl(arg))
          have_ovlp=.true.
          getval=.false.
       else
          select case (trim(arg))
          case ('-h', '--help')
             call print_help()
          case ('-o', '--overlap')
             if (have_ovlp) call abort('Argument Error: Overlap specified twice')
             getval=.true. ! Next argument is overlap file
          case ('-pp', '--pp')
             ppmode=.true.
          case default
             ! Molden filename
             if (have_molden) call abort('Argument Error: Molden specified twice')
             if (status==-1) call abort('Molden filename truncted. Increase file_maxpath or use shorter path')
             molden_file=trim(adjustl(arg))
             have_molden=.true.
          end select
       end if
    end do
    if (.not.have_molden) call abort('Argument Error: No Molden file specified')

    ! Use default overlap filename if nothing provided
    if (.not.have_ovlp) ovlp_filename=trim(adjustl(molden_file))//'.norm'

  end subroutine get_args

  subroutine print_help
    implicit none

    print '(A)', ' Usage: molden_sph2cart [options] <moldenfile>'
    print '(A)', ' '
    print '(A)', ' Options'
    print '(A)', '    -pp, --pp: pre-processing mode'
    print '(A)', '           This is necessary as PySCF will not read Molden greater than 5'
    print '(A)', '    -o, --overlap <overlapfile>'
    print '(A)', '           Overlap file to use (Default: <moldenfile>.norm)'
    print '(A)', '    -h, --help'
    print '(A)', '           Print this help message'
    print '(A)', ' '
    print '(A)', ' Note that Molden file must contain decontracted spherical'
    print '(A)', ' GTO basis as contracted basis sets are not implemented.'
    print '(A)', ' '
    print '(A)', ' To normalise the GTOs, the diagonal of the overlap matrix'
    print '(A)', ' for UN-NORMALISED Cartesian GTOs is read from <overlapfile>'
    print '(A)', ' '
    print '(A)', ' The order of basis functions follows the'
    print '(A)', ' libcint library (https://github.com/sunqm/libcint/)'
    print '(A)', ' as used in PySCF.'
    print '(A)', ' See more details: (https://pyscf.org/user/gto.html#ordering-of-basis-functions)'
    stop
  end subroutine print_help

  subroutine read_overlpd_pyscf(filename,nshells,overlp_diag)
    ! Reads the diagonal of the overlap from PySCF
    ! from a formatted file where each row is the corresponding overlap.
    ! NB: This assumes the same output order as PySCF.
    use iso_fortran_env, only: IOSTAT_END
    use common,          only: get_fileunit,stderr
    use basis,           only: count_basis,maxshell,pyscf_cart_labels,get_ao_indx
    implicit none
    character(len=*),     intent(in) :: filename
    integer,              intent(in) :: nshells(:,:)
    real(dp), allocatable,intent(out):: overlp_diag(:)

    character(100)                   :: line

    integer                          :: nbasis,i,iatom,n
    character(len=maxshell)          :: subsh_label
    character(len=2)                 :: sp
    integer,        allocatable      :: ao_indx(:)
    integer                          :: ovlp_file,ierr

    print '(A)', 'Reading unnormalised Cartesian overlap from: '//trim(filename)

    call get_fileunit(ovlp_file)
    open(unit=ovlp_file,file=filename,action='READ',form='FORMATTED',status='OLD',iostat=ierr)
    if (ierr/=0) call abort('Error in read_overlpd_pyscf: Missing overlap file '//trim(filename))
    ! Count the number of lines (basis functions) in the file
    nbasis=0
    do
       read(ovlp_file,'(A)',iostat=ierr) line
       if (ierr==IOSTAT_END) exit
       nbasis = nbasis + 1
    end do

    if (nbasis/=count_basis(nshells,is_cart=.true.)) then
       write(stderr,*) 'ERROR: Provided overlap has wrong dimensions'
       write(stderr,*) 'Expected no. of basis functions= ',count_basis(nshells,is_cart=.true.)
       call abort('Error in read_overlpd_pyscf: Incorrect number of basis functions for overlap')
    end if

    allocate(overlp_diag(nbasis),stat=ierr)
    if (ierr/=0) call abort('read_overlpd_pyscf: Failed to allocate overlp_diag')
    allocate(ao_indx(nbasis),stat=ierr)
    if (ierr/=0) call abort('read_overlpd_pyscf: Failed to allocate ao_indx')

    ! Now read overlap for real
    rewind(ovlp_file)
    do i=1,nbasis
       read(ovlp_file,*,iostat=ierr) n, sp, iatom, subsh_label, overlp_diag(i)
       if (ierr/=0) call abort('read_overlpd_pyscf: Failed to read overlp_diag')
    end do

    close(ovlp_file)

    ! Reorder overlap to internal Molden order of basis functions
    call get_ao_indx(nshells,pyscf_cart_labels,molden_cart_labels,nbasis,ao_indx,is_cart=.true.)
    overlp_diag = [(overlp_diag(ao_indx(i)), i=1,nbasis)]

    deallocate(ao_indx,stat=ierr)
    if (ierr/=0) call abort('read_overlpd_pyscf: Failed to deallocate ao_indx')

  end subroutine read_overlpd_pyscf

  subroutine write_gamess(data,filename)
    ! Write the molecular orbitals in the same output format as GAMESS.
    use common, only: get_fileunit, abort, lowercase
    use basis,  only: get_nsubshells
    use mo,     only: len_label

    implicit none

    type(mo_data),   intent(in) :: data
    character(len=*),intent(in) :: filename

    integer                     :: out_file
    integer,         parameter  :: ncol=5

    integer,        allocatable :: ao_indx(:)

    character(len_label), allocatable :: ao_labels(:)
    integer :: mo_start,mo_end,imo,n

    integer :: ierr

    if (.not.data%is_cart) call abort('write_gamess: Must have Cartesian GTOs to write GAMESS output.')

    call get_fileunit(out_file)
    open(unit=out_file,file=filename,action='WRITE',form='FORMATTED',iostat=ierr)
    if (ierr/=0) call abort('Failed to open molden file: '//trim(filename))

    call mo_write_basis_info(data,out_file)

    ! Atomic orbital labels are currently in MOLDEN order so we need to sort it
    ! and the actual coefficients according to GAMESS ordering.
    ! First, we get indices that sort atomic orbitals in GAMESS order...
    call mo_get_ao_ordering(data,molden_cart_labels,gamess_cart_labels,ao_indx)
    ! and then reorder the labels.
    allocate(ao_labels(data%nbasis),stat=ierr)
    if (ierr/=0) call abort('write_gamess: Failed to allocate local ao_labels')
    ao_labels = data%ao_labels
    ao_labels = ao_labels(ao_indx)

    ! Write molecular orbitals in GAMESS output with molecular orbitals
    ! written in columns and basis functions in rows.
    write(out_file,'(A)') 'MOs in GAMESS format with Cartesian ordering'

    do mo_start=1,data%num_mo,ncol
       mo_end = min(mo_start+ncol-1, data%num_mo)
       write(out_file,'(11x,5I20)') (imo, imo=mo_start,mo_end)
       write(out_file,'(20x,5ES20.12)') (data%occ(imo), imo=mo_start,mo_end)
       write(out_file,'(21x,5(9x,A1,10x))') ("A" , imo=mo_start,mo_end) ! symmery label

       ! Write basis for selected orbitals in GAMESS order (internally, everything is MOlDEN).
       do n=1,data%nbasis
          write(out_file,'(I5,2x,A,5x,5(1PE20.12))') n, trim(ao_labels(n)), (data%coeffs(ao_indx(n),imo), imo=mo_start,mo_end)
       end do
       write(out_file,'(A)') ' '

    end do
    close(out_file)

    deallocate(ao_indx,stat=ierr)
    if (ierr/=0) call abort('write_gamess: Failed to deallocate ao_indx')
    deallocate(ao_labels,stat=ierr)
    if (ierr/=0) call abort('write_gamess: Failed to deallocate ao_labels')
  end subroutine write_gamess

  subroutine write_hippo(data,filename,pyscf)
    ! Write the transformed molecular orbitals for use in hippo.
    ! This format is can also be used for PySCF but one needs to make sure
    ! to un-normalise the Gaussians.
    use common, only: get_fileunit, lowercase
    use basis,  only: get_nsubshells, pyscf_cart_labels !,maxshell

    implicit none

    type(mo_data),   intent(in) :: data
    character(len=*),intent(in) :: filename
    logical,         intent(in), optional :: pyscf

    logical                     :: l_pyscf
    integer                     :: out_file
    integer,        allocatable :: ao_indx(:)

    integer :: imo,n
    real(dp):: coeff

    integer :: ierr

    l_pyscf = .false.
    if (present(pyscf)) l_pyscf = pyscf

    if (.not.data%is_cart) call abort('write_hippo: Must have Cartesian GTOs to write HIPPO output.')

    call get_fileunit(out_file)
    open(unit=out_file,file=filename,action='WRITE',form='FORMATTED',iostat=ierr)
    if (ierr/=0) call abort('Failed to open molden file: '//trim(filename))

    ! Write header for GTO basis information
    call mo_write_basis_info(data,out_file)

    ! Atomic orbital labels are currently in MOLDEN order so we need to sort it
    ! and the actual coefficients according to GAMESS/PySCF ordering.
    if (l_pyscf) then
       call mo_get_ao_ordering(data,molden_cart_labels,pyscf_cart_labels,ao_indx)
       write(out_file,'(A)') 'MOs with PySCF ordering of basis functions'
    else
       call mo_get_ao_ordering(data,molden_cart_labels,gamess_cart_labels,ao_indx)
       write(out_file,'(A)') 'MOs with GAMESS ordering of basis functions'
    end if

!     ! DEBUG check the orbitals are in the right order
!     ! PySCF style labelling
!     pyscf_labels: block
!       character(20):: cur_label
!       character(2) :: cur_atom
!       character(1) :: l_label
!       character(5) :: subsh_label
!       integer      :: iatom,ish,iangmom,icart,atom_indx,iao,nsh

!       iao=1
!       do iatom=1,data%natoms
!          do iangmom=1,maxshell
!             nsh = data%nshell(iangmom,iatom)
!             if (nsh==0) cycle ! Empty shell
!             do ish=1,nsh
!                do icart=1,get_nsubshells(iangmom-1,is_cart=.true.)

!                   cur_label = data%ao_labels(ao_indx(iao))
!                   print *, iao, cur_label
!                   read(cur_label,*) cur_atom, atom_indx, subsh_label
!                   subsh_label = trim(lowercase(subsh_label))

!                   ! HACK Species not stored for now so assume ispecies=iatom
!                   select case(len_trim(subsh_label))
!                   case(1)
!                      if (trim(lowercase(subsh_label))=='s') then
!                         l_label='s'
!                      else
!                         l_label='p'
!                      end if
!                   case(2)
!                      l_label='d'
!                   case(3)
!                      l_label='f'
!                   case(4)
!                      l_label='g'
!                   end select
!                   if (trim(lowercase(subsh_label))=='s') then
!                      write(100,200) iatom-1,cur_atom,iatom,ish+(iangmom-1),l_label
!                   else
!                      write(100,200) iatom-1,cur_atom,iatom,ish+(iangmom-1),l_label//trim(subsh_label)
!                   end if
! 200               format(I0,A2,I0,1x,I0,A)

!                   iao = iao+1
!                end do
!             end do
!          end do
!       end do
!     end block pyscf_labels

    do imo=1,data%num_mo
       write(out_file,'(5x,A,1x,I5)') 'MO',imo
       write(out_file,'(A,"=",T10,13x,A5)') 'Spin', 'alpha' ! TODO Implement spin polarisation
       write(out_file,'(A,"=",T10,ES18.10)') 'Eng',data%eng(imo)
       write(out_file,'(A,"=",T10,ES18.10)') 'Occ',data%occ(imo)

       do n=1,data%nbasis
          if (l_pyscf) then
             ! PYSCF uses un-normalised Gaussians but internally (Moldens+GAMESS) we now have normalised GTOs
             coeff = data%coeffs(ao_indx(n),imo) / sqrt(data%norm(ao_indx(n)))
          else
             coeff = data%coeffs(ao_indx(n),imo)
          end if
          write(out_file,'(I5,1PE20.10)') n, coeff
       end do
    end do
    close(out_file)

    deallocate(ao_indx,stat=ierr)
    if (ierr/=0) call abort('write_hippo: Failed to deallocate ao_indx')
  end subroutine write_hippo

  subroutine write_pp_file(data,filename)
    ! Writes pre-processing file with spherical, basis set and orbitals in PySCF order.
    use basis, only: molden_sph_labels, pyscf_sph_labels
    implicit none
    type(mo_data), intent(in)   :: data
    character(len=*),intent(in) :: filename
    integer                     :: pp_file,imo,n

    integer,        allocatable :: ao_indx(:)
    integer                     :: ierr

    call get_fileunit(pp_file)

    ! Order orbitals a la PySCF
    if (data%is_cart) then
       call abort('write_pp_file: Orbitals should be in spherical basis set')
    end if
    print '(A)',  ' Writing spherical GTO for pre-processing in PySCF format to '//trim(filename)

    open(unit=pp_file,file=filename,action='WRITE',form='FORMATTED',status='REPLACE',iostat=ierr)
    call mo_write_basis_info(data,pp_file)

    call mo_get_ao_ordering(data,molden_sph_labels,pyscf_sph_labels,ao_indx)
    write(pp_file,'(A)') 'MOs with PySCF ordering of basis functions'

    do imo=1,data%num_mo
       write(pp_file,'(5x,A,1x,I5)') 'MO',imo
       write(pp_file,'(A,"=",T10,13x,A5)') 'Spin', 'alpha' ! TODO Implement spin polarisation
       write(pp_file,'(A,"=",T10,ES18.10)') 'Eng',data%eng(imo)
       write(pp_file,'(A,"=",T10,ES18.10)') 'Occ',data%occ(imo)

       do n=1,data%nbasis
          write(pp_file,'(I5,1PE20.10)') n, data%coeffs(ao_indx(n),imo)
       end do
    end do
    close(pp_file)

    deallocate(ao_indx,stat=ierr)
    if (ierr/=0) call abort('write_pp_file: Failed to deallocate ao_indx')
  end subroutine write_pp_file
end program molsph2cart
