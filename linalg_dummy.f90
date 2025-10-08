!=============================================================!
!                       L I N A L G                           !
! Dummy module if LAPACK is not installed.                    !
! It basically defines a wrapper to intrinsic matmul to       !
! minimise the burden on calling program but honestly....     !
!-------------------------------------------------------------!
!              Author: Visagan Ravindran                      !
!=============================================================!
module linalg
  use common, only: dp, abort, stderr
  implicit none

  private

  public :: matrix_mul
  public :: pinv

  interface matrix_mul
     module procedure :: matrix_mul_re
  end interface matrix_mul

  interface pinv
     module procedure :: pinv_re
  end interface pinv

  public :: print_mat

contains

  subroutine print_mat(A,zerotol)
    implicit none
    real(dp), intent(in) :: A(:,:)
    real(dp), intent(in), optional :: zerotol

    real(dp) :: tol
    integer :: i,j

    tol=1e-10_dp
    if (present(zerotol)) tol=zerotol

    do i=1,size(A,1)
       do j=1,size(A,2)
          if (abs(A(i,j))<tol) then
             write(*,'(7x,I1,7x)',advance='no') 0
          else
             write(*,'(G14.8,1x)',advance='no') A(i,j)
          end if
       end do
       write(*,'(A)') ''
    end do
  end subroutine print_mat

  subroutine matrix_mul_re(A,B,C)
    !============================================================!
    ! Wrapper to Fortran MATMUL to do matrix multiplication      !
    !                      C = A * B                             !
    ! where op(X) is one of op(X)=X or op(X) = X^T               !
    ! IMPORTANT: The result matrix must be allocated with the    !
    ! correct shape prior to entry.                              !
    !------------------------------------------------------------!
    ! Arguments                                                  !
    ! A (in) :: first matrix                                     !
    ! B (in) :: second matrix                                    !
    ! C (inout) :: result                                        !
    !------------------------------------------------------------!
    ! Necessary conditions                                       !
    ! C must be allocated with the correct shape for result      !
    ! prior to entry.                                            !
    ! Number of columns in A = number of rows in B               !
    !============================================================!
    implicit none
    real(dp), intent(in) :: A(:,:)
    real(dp), intent(in) :: B(:,:)
    real(dp), intent(inout) :: C(:,:)

    integer  :: m, k, n, nrowB

    m=size(A,1) ; k=size(A,2)
    n=size(B,2); nrowB=size(B,1)

    ! Check if we can multiply them, i.e. no. of columns of A match no. of rows of B
    if (k/=nrowB) then
       write(stderr,*) 'MATRIX MULTIPLICATION ERROR'
       write(stderr,*) 'No. of columns in A does not match no. of columns in B'
       write(stderr,*) 'shape(A)= ', shape(A), 'shape(B)= ', shape(B)
       call abort('Error in matrix_mul: Cannot multiply matrices - incompatible shapes')
    end if

    if (m/=size(C,1).or.n/=size(C,2)) then
       write(stderr,*) 'MATRIX MULTIPLICATION ERROR'
       write(stderr,*) 'Output matrix has wrong shape: ', shape(C)
       write(stderr,*) 'shape(A)= ', shape(A), 'shape(B)= ', shape(B)
       write(stderr,*) 'Expected shape',m,n
       call abort('Error in matrix_mul: Wrong output shape')
    end if

    C = matmul(A,B)
  end subroutine matrix_mul_re

  subroutine pinv_re(A,Ainv,zerotol)
    implicit none
    real(dp), intent(in) :: A(:,:)
    real(dp), intent(inout) :: Ainv(:,:)
    real(dp), intent(in), optional ::zerotol


    call abort('Error in pinv: LAPACK required to use.')
  end subroutine pinv_re

end module linalg
