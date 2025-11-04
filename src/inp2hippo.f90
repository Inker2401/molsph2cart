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
!                             I N P 2 C A R T                                  !
! This program reads the GAMESS style output from Mokit and re-writes it to    !
! hippo format. Note a molden file is still required to read the actual info,  !
! the inp file only is read for the orbitals (occupancies and energies from    !
! Molden)                                                                      !
!------------------------------------------------------------------------------!
!                        Author: Visagan Ravindran                             !
!==============================================================================!

program inp2hippo
  use common, only: dp, max_filepath, abort, get_fileunit
  use mo,     only: mo_data, mo_deallocate

  character(max_filepath) :: molden_file,gamess_file
  type(mo_data)           :: current_data
  logical :: exist
  integer :: status

  if (command_argument_count()/=1) call print_help()
  call get_command_argument(1,molden_file,status=status)
  if (status==-1) call abort('Molden filename truncted. Increase file_maxpath or use shorter path')

  gamess_file=trim(molden_file)//'.inp'
  inquire(file=trim(gamess_file), exist=exist)
  if (.not.exist) call abort('inp2hippo: GAMESS file '//trim(gamess_file)//' does not exist.')

  ! Read the Molden file. The call below deallocates the any existing MOs
  ! and initialises data to Cartesian with GAMESS style ordering for labels.
  call init_modata(current_data,trim(molden_file))

  ! Now read the coefficients from GAMESS
  call read_gamess(current_data,trim(gamess_file))

  ! Write hippo output
  call write_hippo(current_data,trim(molden_file)//'.hippo')

  ! Finished:)
  call mo_deallocate(current_data)
contains

  subroutine print_help
    print '(A)', 'inp2hippo <moldenfile>'
    print '(A)', ' '
    print '(A)', 'Molecular geometry and other properties are read from <moldenfile>'
    print '(A)', 'Ony the molecular orbital coefficients are read from <moldenfile>.inp'
    stop
  end subroutine print_help

  subroutine init_modata(data,filename)
    ! Initialises mo_data from a molden file and unintialise coefficients.
    ! If the Molden is in spherical, it is converted to an appropriate Cartesian basis.
    use mo,    only: mo_molden_read, mo_set_ao_labels, mo_get_ao_ordering
    use basis, only: count_basis, molden_cart_labels, gamess_cart_labels

    implicit none
    type(mo_data), intent(inout) :: data
    character(len=*), intent(in) :: filename

    integer, allocatable         :: ao_indx(:)

    integer :: n,ierr

    call mo_deallocate(data)
    call mo_molden_read(data,trim(adjustl(filename)))
    print '(A)', ' '

    if (.not.data%is_cart) then
       data%is_cart=.true.
       data%nbasis=count_basis(data%nshell,data%is_cart)
       print '(A,I5)', 'Initialising Cartesian basis of size: ', data%nbasis

       deallocate(data%coeffs,data%ao_labels,stat=ierr)
       if (ierr/=0) call abort('Error in init_modata: Failed to deallocate existing data')

       ! Get new labels
       data%have_labels=.false.
       call mo_set_ao_labels(data)

       allocate(data%coeffs(data%nbasis,data%num_mo),stat=ierr)
       if (ierr/=0) call abort('Error in init_modata: Failed to allocate new coefficients')
    end if

    ! Order the labels to GAMESS ordering
    allocate(ao_indx(data%nbasis),stat=ierr)
    if (ierr/=0) call abort('init_modata: Failed to allocate ao_indx')
    call mo_get_ao_ordering(data,molden_cart_labels,gamess_cart_labels,ao_indx)

    data%ao_labels = [ (data%ao_labels(ao_indx(n)), n=1,data%nbasis) ]

    ! Zero coefficients
    data%coeffs=0.0_dp

    deallocate(ao_indx,stat=ierr)
    if (ierr/=0) call abort('init_modata: Failed to deallocate ao_indx')
  end subroutine init_modata

  subroutine read_gamess(data,filename)
    ! Read molecular orbital coefficients from GAMESS file
    use iso_fortran_env, only: IOSTAT_END
    implicit none
    type(mo_data), intent(inout) :: data
    character(len=*), intent(in) :: filename

    character(200) :: line
    integer :: gamess_file
    integer :: nline,nleft,idum1,idum2,i,j
    integer :: ierr

    ! Make sure things are appropriately initialised for Cartesian!
    if (.not.data%is_cart) call abort('read_gamess: Basis set not initialised in Cartesian coordinates!')

    call get_fileunit(gamess_file)
    open(unit=gamess_file,file=trim(filename),action='READ',form='FORMATTED',status='OLD',iostat=ierr)
    if (ierr/=0) call abort('read_gamess: Failed to read '//trim(filename))
    print '(A)', 'Reading GAMESS orbitals from '//trim(filename)

    nline = data%nbasis/5
    nleft = data%nbasis - 5*nline

    do
       read(gamess_file,'(A)',iostat=ierr) line
       if (index(trim(line),'$VEC')>0) exit
       if (ierr==IOSTAT_END) call abort('read_gamess: Reached EOF without finding orbitals')
    end do

    do i=1,data%num_mo

       do j=1,nline
          read(gamess_file,*,iostat=ierr) idum1,idum2, data%coeffs(5*j-4:5*j,i)
          if (ierr/=0) call abort('read_gamess: Could not read MO coefficients')
       end do

       if (nleft>0) then
          read(gamess_file,*,iostat=ierr) idum1,idum2, data%coeffs(5*j-4:data%nbasis,i)
       end if
    end do

    close(gamess_file)
  end subroutine read_gamess

  subroutine write_hippo(data,filename)
    use mo, only: mo_write_basis_info
    implicit none
    type(mo_data), intent(inout) :: data
    character(len=*), intent(in) :: filename

    integer :: hippo_file,n,i
    integer :: ierr

    ! Make sure things are appropriately initialised for Cartesian!
    if (.not.data%is_cart) call abort('read_gamess: Basis set not initialised in Cartesian coordinates!')

    call get_fileunit(hippo_file)
    open(unit=hippo_file,file=trim(filename),action='WRITE',form='FORMATTED',status='REPLACE',iostat=ierr)
    if (ierr/=0) call abort('write_hippo: Failed to write '//trim(filename))
    print '(A)', 'Writing hippo orbitals from '//trim(filename)

    do i=1,data%num_mo
       write(hippo_file,'(5x,A,1x,I5)') 'MO',i
       write(hippo_file,'(A,"=",T10,13x,A5)') 'Spin', 'alpha' ! TODO Implement spin polarisation
       write(hippo_file,'(A,"=",T10,ES18.10)') 'Eng',data%eng(i)
       write(hippo_file,'(A,"=",T10,ES18.10)') 'Occ',data%occ(i)

       do n=1,data%nbasis
          write(hippo_file,'(I5,1PE20.10)') n, data%coeffs(n,i)
       end do
    end do
    close(hippo_file)
  end subroutine write_hippo
end program inp2hippo
