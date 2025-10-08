!=============================================================!
!                       L I N A L G                           !
! This module defines some common functions for linear algebra!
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

  subroutine matrix_mul_re(A,B,C,opA,opB,alpha,beta)
    !============================================================!
    ! Wrapper to LAPACK dgemm to do matrix multiplication        !
    !            C = alpha * (op(A)*op(B)) + beta * op(C)        !
    ! where op(X) is one of op(X)=X or op(X) = X^T               !
    ! IMPORTANT: The result matrix must be allocated with the    !
    ! correct shape prior to entry.                              !
    !------------------------------------------------------------!
    ! Arguments                                                  !
    ! A (in) :: first matrix                                     !
    ! B (in) :: second matrix                                    !
    ! C (inout) :: result                                        !
    ! See LAPACK documentation for dgemm remaining arguments.    !
    !------------------------------------------------------------!
    ! Necessary conditions                                       !
    ! C must be allocated with the correct shape for result      !
    ! prior to entry.                                            !
    ! Number of columns in op(A) = number of rows in op(B)       !
    !============================================================!
    implicit none
    real(dp), intent(in) :: A(:,:)
    real(dp), intent(in) :: B(:,:)
    real(dp), intent(inout) :: C(:,:)
    real(dp), intent(in), optional :: alpha
    real(dp), intent(in), optional :: beta
    character,intent(in), optional :: opA
    character,intent(in), optional :: opB

    character :: l_opA, l_opB
    real(dp)  :: lalpha, lbeta

    integer  :: m, k, n, nrowB, lda, ldb, ldc

    lalpha=1.0_dp; lbeta=0.0_dp ; l_opA='N'; l_opB='N'
    if (present(alpha)) lalpha=alpha
    if (present(beta)) lbeta=beta
    if (present(opA)) l_opA=opA
    if (present(opB)) l_opB=opB

    if (l_opA=='N') then
       m=size(A,1) ; k=size(A,2); lda=m
    else if (l_opA=='T') then
       m=size(A,2) ; k=size(A,1); lda=k
    else
       call abort('Error in matrix_mul: Unknown opA: '//l_opA)
    end if

    if (l_opB=='N') then
       n=size(B,2); nrowB=size(B,1); ldb=k
    else if (l_opB=='T') then
       n=size(B,1); nrowB=size(B,2); ldb=n
    else
       call abort('Error in matrix_mul: Unknown opB: '//l_opB)
    end if

    ldc = m
    ! Check if we can multiply them, i.e. no. of columns of A match no. of rows of B
    if (k/=nrowB) then
       write(stderr,*) 'MATRIX MULTIPLICATION ERROR'
       write(stderr,*) 'No. of columns in A does not match no. of columns in B'
       write(stderr,*) 'shape(A)= ', shape(A), 'shape(B)= ', shape(B)
       write(stderr,*) 'opA= '//l_opA, ' opB=' //l_opB
       call abort('Error in matrix_mul: Cannot multiply matrices - incompatible shapes')
    end if

    if (m/=size(C,1).or.n/=size(C,2)) then
       write(stderr,*) 'MATRIX MULTIPLICATION ERROR'
       write(stderr,*) 'Output matrix has wrong shape: ', shape(C)
       write(stderr,*) 'shape(A)= ', shape(A), 'shape(B)= ', shape(B)
       write(stderr,*) 'opA= '//l_opA, ' opB=' //l_opB
       write(stderr,*) 'Expected shape',m,n
       call abort('Error in matrix_mul: Wrong output shape')
    end if

    call dgemm(l_opA,l_opB,m,n,k,lalpha,A,lda,B,ldb,lbeta,C,ldc)
  end subroutine matrix_mul_re

  subroutine pinv_re(A,Ainv,zerotol)
    !============================================================!
    ! Calculates the pseudoinverse of a matrix using singular    !
    ! value decomposition (SVD) using dgevsd.                    !
    ! IMPORTANT: The pseudoinverse of A must be allocated        !
    ! prior to entry.                                            !
    !                                                            !
    ! The tolerance for determining zero entries by default is   !
    ! based on the relation                                      !
    !     epsilon(1.0_dp) * max(m,n) * max(sigma_ii)             !
    ! where m and n are the no. of rows and columns of A         !
    ! and sigma is obtained via SVD                              !
    !                A = U Sigma V^T                             !
    ! where U is an orthogonal matrix of shape(m,n)              !
    ! VT is the transpose of an orthogonal matrix of shape(n,n)  !
    !------------------------------------------------------------!
    ! Arguments                                                  !
    ! A (in) :: original matrix                                  !
    ! Ainv (inout) :: inverse of matrix A                        !
    ! zerotol (inout) :: tolerance for zero entries              !
    !------------------------------------------------------------!
    ! Necessary conditions                                       !
    ! C must be allocated with the correct shape for result      !
    ! prior to entry.                                            !
    ! Number of columns in A = number of rows in B               !
    !============================================================!
    implicit none
    real(dp), intent(in) :: A(:,:)
    real(dp), intent(inout) :: Ainv(:,:)
    real(dp), intent(in), optional ::zerotol

    real(dp), allocatable, dimension(:,:) :: U, VT, sigma_inv, temp
    real(dp), allocatable, dimension(:) :: S,work

    integer  :: lwork, info, lda, ldu, ldvt

    real(dp) :: tol
    integer  :: m, n, i
    integer  :: stat

    m=size(A,1); n=size(A,2)
    lda=m; ldu=m; ldvt=n

    allocate(U(m,m),VT(n,n),S(min(m,n)),stat=stat)
    if (stat/=0) call abort('Error in pinv: Failed to allocate workspace')

    lwork=-1
    allocate(work(1),stat=stat)
    if (stat/=0) call abort('Error in pinv: Failed to allocate work for workspace query')

    ! Query workspace and then reallocate workspace
    call dgesvd('A','A', m, n, A, lda, S, U, ldu, VT, ldvt, work, lwork, info)

    lwork=nint(work(1))
    deallocate(work,stat=stat)
    if (stat/=0) call abort('Error in pinv: Failed to reset work')
    allocate(work(lwork),stat=stat)
    if (stat/=0) call abort('Error in pinv: Failed to allocate work')

    ! Perform SVD
    call dgesvd('A','A', m, n, A, lda, S, U, ldu, VT, ldvt, work, lwork, info)
    if (info /= 0) then
       write(stderr,*) 'PINV ERROR, SVD failed, info =', info
       call abort('Error in pinv: Failed to perform SVD')
    end if

    deallocate(work,stat=stat)
    if (stat/=0) call abort('Error in pinv: Failed to deallocate work')

    ! Compute psuedoinverse of Sigma
    allocate(sigma_inv(n,m),stat=stat)
    if (stat/=0) call abort('Error in pinv: Failed to allocate Sigma_inv')
    sigma_inv=0.0_dp

    ! Matlab/GNU octave style precision
    tol=max(m,n) * epsilon(1.0_dp) * maxval(S)
    if (present(zerotol)) tol=zerotol
    do i=1,size(S)
       if (abs(S(i))>tol) sigma_inv(i,i) = 1.0_dp/S(i)
    end do

    deallocate(S,stat=stat)
    if (stat/=0) call abort('Error in pinv: Failed to deallocate S')

    ! Compute psuedoinverse
    allocate(temp(n,m),stat=stat)
    if (stat/=0) call abort('Error in pinv: Failed to allocate temp.')
    call matrix_mul_re(VT, sigma_inv, temp, opA='T')
    call matrix_mul_re(temp, U, Ainv, opB='T')

    ! Clean up
    deallocate(sigma_inv, U, VT, temp, stat=stat)
    if (stat/=0) call abort('Error in pinv: Failed to deallocate workspace.')

  end subroutine pinv_re

end module linalg
