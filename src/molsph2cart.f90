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
  use common, only: max_filepath
  use mo
  implicit none

  character(len=max_filepath) :: molden_file,filename
  type(mo_data)               :: current_data

  ! Get command line arguments
  if (command_argument_count()/=1) call print_help()
  call get_command_argument(1,molden_file)
  call mo_molden_read(current_data,trim(adjustl(molden_file)))
  print '(A)', ' '

  ! Transform from spherical to Cartesian GTOs
  call mo2cart(current_data)
  print '(A)', ' '

  ! Write a new Molden file containing Cartesian Gaussians
  filename=trim(adjustl(molden_file))//'.cart'
  print '(A)', 'Writing new Molden with Cartesian Gaussians to: '//trim(filename)
  call mo_molden_write(current_data,trim(filename))

  ! Write GAMESS output
  filename=trim(adjustl(molden_file))//'.gamess'
  print '(A)', 'Writing Cartesian GTOs in GAMESS format to: '//trim(filename)
  call write_gamess(current_data,trim(filename))

  ! Write HIPPO output
  filename=trim(adjustl(molden_file))//'.hippo'
  print '(A)', 'Writing Cartesian GTOs for use in HIPPO: '//trim(filename)
  call write_hippo(current_data,trim(filename))

  ! Write PySCF output
  filename=trim(adjustl(molden_file))//'.pyscf'
  print '(A)', 'Writing Cartesian GTOs for use in PySCF: '//trim(filename)
  call write_hippo(current_data,trim(filename),pyscf=.true.)

contains

  subroutine print_help
    implicit none

    print '(A)', ' Usage: molden_sph2cart <moldenfile>'
    print '(A)', ' '
    print '(A)', ' Note that Molden file must contain decontracted basis'
    print '(A)', ' as contracted basis sets are not implemented.'

  end subroutine print_help

  subroutine get_ao_ordering(data,srcorder,outorder,ao_indx)
    !============================================================!
    ! Gets the sorting index that orders subshells of a given    !
    ! from one order to another. This overall order stays        !
    ! the same, i.e.                                             !
    !   1) atom                                                  !
    !   2) orbital angular momentum                              !
    !   3) shells                                                !
    !   4) subshells <-- This changes!                           !
    ! The main purpose of this routine is to facilitate          !
    ! interoperability between codes where the order of subshells!
    ! may differ.                                                !
    !                                                            !
    ! srcorder and outorder are arrays of shape(nsubsh,maxshell) !
    ! where the first dimension runs along angular momentum      !
    ! subshells (e.g. px,py,pz) while the second along orbital   !
    ! angular momentum.                                          !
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
    use basis,  only: get_nsubshells

    implicit none
    type(mo_data), intent(in)               :: data
    character(len=*), intent(in)            :: srcorder(:,:)
    character(len=*), intent(in)            :: outorder(:,:)
    integer,       intent(out), allocatable :: ao_indx(:)

    integer                     :: nsh,ncart
    integer                     :: iatom,iangmom,ish
    integer                     :: ao_start,ao_end
    integer                     :: ierr

    if (.not. all(shape(srcorder)==shape(outorder))) then
       call abort('get_gamess_ordering: srcorder and outorder do not have the same shape.')
    end if

    allocate(ao_indx(data%nbasis),stat=ierr)
    if(ierr/=0) call abort('get_gamess_ordering: Failed to allocate ao_indx')

    ao_start=1
    ! Loop around all GTO shells
    do iatom=1,data%natoms
       do iangmom=1,maxshell
          nsh = data%nshell(iangmom,iatom)
          if (nsh==0) cycle ! Empty shell
          ncart = get_nsubshells(iangmom-1,is_cart=.true.)
          ! For each shell, we have a set of of Cartesian functions
          do ish=1,nsh
             ! Set overall end of overall atomic orbital index
             ao_end = ao_start + ncart - 1
             ao_indx(ao_start:ao_end) = ao_start - 1 + &
                  get_sort_index(ncart,len(srcorder),&
                  srcorder(1:ncart,iangmom),outorder(1:ncart,iangmom))

             ! Advance atomic orbital counter
             ao_start = ao_start + ncart
          end do ! ish
       end do ! iangmom
    end do ! iatom
  end subroutine get_ao_ordering

  subroutine write_gamess(data,filename)
    use common, only: get_fileunit, abort, lowercase
    use basis,  only: get_nsubshells
    use mo,     only: mo_write_basis_info, len_label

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
    call get_ao_ordering(data,molden_cart_labels,gamess_cart_labels,ao_indx)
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
    use common, only: get_fileunit, abort, lowercase
    use basis,  only: get_nsubshells
    use mo,     only: mo_write_basis_info

    implicit none

    type(mo_data),   intent(in) :: data
    character(len=*),intent(in) :: filename
    logical,         intent(in), optional :: pyscf

    logical                     :: l_pyscf
    integer                     :: out_file
    integer,        allocatable :: ao_indx(:)

    integer :: imo,n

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
       call get_ao_ordering(data,molden_cart_labels,pyscf_cart_labels,ao_indx)
       write(out_file,'(A)') 'MOs with PySCF ordering of basis functions'
    else
       call get_ao_ordering(data,molden_cart_labels,gamess_cart_labels,ao_indx)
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
          write(out_file,'(I5,1PE20.10)') n, data%coeffs(ao_indx(n),imo)
       end do
    end do
    close(out_file)

    deallocate(ao_indx,stat=ierr)
    if (ierr/=0) call abort('write_hippo: Failed to deallocate ao_indx')
  end subroutine write_hippo
end program molsph2cart
