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
!                       L I N A L G                           !
! Dummy module if LAPACK is not installed.                    !
! It basically defines a wrapper to intrinsic matmul to       !
! minimise the burden on calling program but honestly....     !
!-------------------------------------------------------------!
!              Author: Visagan Ravindran                      !
!=============================================================!
submodule (linalg) linalg_dummy
  use common, only: dp, abort, stderr
  implicit none

contains

  subroutine matrix_mul_re(A,B,C,opA,opB,alpha,beta)
    !============================================================!
    ! Wrapper to Fortran MATMUL to do matrix multiplication      !
    !            C = alpha * (op(A)*op(B)) + beta * op(C)        !
    ! where op(X) is one of op(X)=X or op(X) = X^T               !
    ! IMPORTANT: The result matrix must be allocated with the    !
    ! correct shape prior to entry.                              !
    !------------------------------------------------------------!
    ! Arguments                                                  !
    ! usrA (in) :: first matrix                                  !
    ! usrB (in) :: second matrix                                 !
    ! C (inout) :: result                                        !
    ! See LAPACK documentation for dgemm for remaining arguments !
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
    character,intent(in), optional :: opA
    character,intent(in), optional :: opB
    real(dp), intent(in), optional :: alpha
    real(dp), intent(in), optional :: beta

    character :: l_opA, l_opB
    real(dp)  :: lalpha, lbeta
    real(dp), dimension(:,:),allocatable :: lA,lB
    integer  :: m, k, n, nrowB

    integer :: ierr

    lalpha=1.0_dp; lbeta=0.0_dp ; l_opA='N'; l_opB='N'
    if (present(alpha)) lalpha=alpha
    if (present(beta)) lbeta=beta
    if (present(opA)) l_opA=opA
    if (present(opB)) l_opB=opB

    ! Set local matrices
    m=size(A,1); n=size(A,2)
    if (l_opA=='N') then
       allocate(lA(m,n),stat=ierr)
       if (ierr/=0) call abort('Error in matrix_mul: Failed to allocate local copy of A')
       lA=A
    else if(l_opA=='T') then
       allocate(lA(n,m),stat=ierr)
       if (ierr/=0) call abort('Error in matrix_mul: Failed to allocate local copy of A')
       lA=transpose(A)
    else
       call abort('Error in matrix_mul: Unknown opA '//l_opA)
    end if

    m=size(B,1); n=size(B,2)
    if (l_opB=='N') then
       allocate(lB(m,n),stat=ierr)
       if (ierr/=0) call abort('Error in matrix_mul: Failed to allocate local copy of B')
       lB=B
    else if(l_opB=='T') then
       allocate(lB(n,m),stat=ierr)
       if (ierr/=0) call abort('Error in matrix_mul: Failed to allocate local copy of B')
       lB=transpose(B)
    else
       call abort('Error in matrix_mul: Unknown opB '//l_opB)
    end if

    ! Check if we can multiply them, i.e. no. of columns of A match no. of rows of B
    m=size(lA,1) ; k=size(lA,2)
    n=size(lB,2); nrowB=size(lB,1)

    if (k/=nrowB) then
       write(stderr,*) 'MATRIX MULTIPLICATION ERROR'
       write(stderr,*) 'No. of columns in A does not match no. of rows in B'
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

    ! Perform multiplication and then return result
    C = lalpha * matmul(lA,lB) + lbeta * C

    deallocate(lA,stat=ierr)
    if (ierr/=0) call abort('Error in matrix_mul: Failed to deallocate local copy of A')
    deallocate(lB,stat=ierr)
    if (ierr/=0) call abort('Error in matrix_mul: Failed to deallocate local copy of B')
  end subroutine matrix_mul_re

  subroutine pinv_re(A,Ainv,zerotol)
    implicit none
    real(dp), intent(in) :: A(:,:)
    real(dp), intent(inout) :: Ainv(:,:)
    real(dp), intent(in), optional ::zerotol


    call abort('Error in pinv: LAPACK required to use.')
  end subroutine pinv_re

end submodule linalg_dummy
