program test_linalg
  use common, only: dp, abort
  use linalg

  implicit none
  integer ,parameter :: lmax=5
  real(dp),parameter :: zerotol=5e-10_dp
  real(dp),dimension(3,3) :: testA,testB,testC,expC
  integer            :: l
  logical            :: have_issues


  ! Check we can mutiply matrices
  testB = reshape([1,2,3,4,5,6,7,8,9], shape=[3,3])
  testA = transpose(testB)

  print *, 'Checking multiplication'
  expC = matmul(testA,testB)
  call matrix_mul(testA,testB,testC)
  if (any(abs(expC-testC)>zerotol)) call abort('MATRIX MULTIPLICATION DOES NOT WORK')

  expC = 2.0_dp*matmul(testA,testB) + 3*expC
  call matrix_mul(testA,testB,testC,alpha=2.0_dp,beta=3.0_dp)
  if (any(abs(expC-testC)>zerotol)) call abort('MATRIX MULTIPLICATION WITH SCALARS DOES NOT WORK')
  print '(A,/)', ' Matrix multiplcation works...'

  ! TODO SVD test

  ! Check inverses
  have_issues=.false.
  print *,'Checking transformation matrice'
  do l=0,lmax
     call check_l(l)
  end do
  if (have_issues) call abort('ONE OR MORE TRANSFORMATION MATRICES ARE WRONG')
  print '(A,/)', ' Inverses appear correct...'
contains

  subroutine check_l(l, print_T)
    use basis, only: cart2sph,  get_nsubshells
    implicit none
    integer, intent(in) :: l
    logical, intent(in), optional :: print_T

    integer, parameter :: unit=20
    logical :: do_print

    real(dp), dimension(:,:), allocatable :: c2s, test_c2s
    integer :: ncart, nsph,i,j

    character(len=80) :: iomsg, test_file,line
    integer :: iostat

    do_print=.false.
    if (present(print_T)) do_print=print_T

    ncart=get_nsubshells(l,is_cart=.true.)
    nsph=get_nsubshells(l,is_cart=.false.)

    allocate(test_c2s(nsph,ncart))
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

    close(unit)

    call cart2sph(l,c2s)
    print *, 'Checking l=', l

    if (do_print) then
       print *, 'Expected'
       call print_mat(test_c2s)
       print *, ' '
       print *, 'Obtained'
       call print_mat(c2s)
       print *, ' '
    end if

    ! Compare matrices
    c2s = abs(c2s-test_c2s)

    if (any(c2s>zerotol)) then
       print *, 'ERROR l=',l, ' c2s matrix not correct'
       have_issues=.true.
    end if

    print *, ' '

    deallocate(c2s,test_c2s)
  end subroutine
end program test_linalg
