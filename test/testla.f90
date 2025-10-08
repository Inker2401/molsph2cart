program test_linalg
  use common, only: dp
  use linalg

  implicit none
  logical, parameter :: analytic=.false.
  integer ,parameter :: lmax=3
  real(dp),parameter :: zerotol=1e-10_dp

  integer            :: l

  ! Check inverses
  do l=0,lmax
     call check_l(l)
  end do

contains

  subroutine check_l(l, print_T)
    use basis, only: cart2sph, sph2cart, get_nsubshells
    implicit none
    integer, intent(in) :: l
    logical, intent(in), optional :: print_T

    integer, parameter :: unit=20
    logical :: do_print

    real(dp), dimension(:,:), allocatable :: c2s, s2c,test_c2s,test_s2c
    integer :: ncart, nsph,i,j

    character(len=80) :: iomsg, test_file,line
    integer :: iostat

    do_print=.false.
    if (present(print_T)) do_print=print_T

    ncart=get_nsubshells(l,is_cart=.true.)
    nsph=get_nsubshells(l,is_cart=.false.)

    allocate(test_c2s(nsph,ncart),test_s2c(ncart,nsph))
    write(test_file,'("transmat_l_",I0,".txt")') l

    ! Read test matrices
    open(unit=unit,file=trim(adjustl(test_file)),form='FORMATTED',action='READ',status='OLD',iostat=iostat,iomsg=iomsg)
    if (iostat/=0) then
       print *,trim(iomsg)
       stop 1
    end if

    read(unit,'(A)') line
    read(unit,'(A)') line
    read(unit,*) ((test_c2s(i,j), j=1,ncart), i=1,nsph)
    read(unit,'(A)') line
    read(unit,*) ((test_s2c(i,j), j=1,nsph), i=1,ncart)

    close(unit)

    call cart2sph(l,c2s)
    call sph2cart(l,s2c,analytic)
    print *, 'Checking l=', l

    if (do_print) then
       print *, 'Cartesian to Spherical'
       print *, 'Expected'
       call print_mat(test_c2s)
       print *, ' '
       print *, 'Obtained'
       call print_mat(c2s)
       print *, ' '

       print *, 'Spherical to Cartesian'
       print *, 'Expected'
       call print_mat(test_s2c)
       print *, ' '
       print *, 'Obtained'
       call print_mat(s2c)
       print *, ' '
    end if

    ! Compare matrices
    c2s = abs(c2s-test_c2s)
    s2c = abs(s2c-test_s2c)

    if (any(c2s>zerotol)) print *, 'ERROR l=',l, ' c2s matrix not correct'
    if (any(s2c>zerotol)) print *, 'ERROR l=',l, ' s2c matrix not correct'

    print *, ''

    deallocate(c2s,s2c,test_c2s,test_s2c)
  end subroutine
end program test_linalg
