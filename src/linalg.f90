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
! This module defines some common functions for linear algebra!
!-------------------------------------------------------------!
!              Author: Visagan Ravindran                      !
!=============================================================!
module linalg
  use common, only: dp
  implicit none

  private

  public :: print_mat
  public :: matrix_mul
  public :: pinv

  interface matrix_mul
     module procedure :: matrix_mul_re
  end interface matrix_mul

  interface pinv
     module procedure :: pinv_re
  end interface pinv

  interface
     module subroutine matrix_mul_re(A,B,C,opA,opB,alpha,beta)
       ! Performs matrix multiplication
       ! C = alpha * (op(A)*op(B)) + beta * op(C)
       implicit none
       real(dp), intent(in) :: A(:,:)  ! first matrix
       real(dp), intent(in) :: B(:,:)  ! second matrix
       real(dp), intent(inout) :: C(:,:) ! result
       character,intent(in), optional :: opA   ! same as dgemm
       character,intent(in), optional :: opB   ! same as dgemm
       real(dp), intent(in), optional :: alpha ! see above (default 1.0)
       real(dp), intent(in), optional :: beta  ! see above (default 0.0)
     end subroutine matrix_mul_re

     module subroutine pinv_re(A,Ainv,zerotol)
       ! Finds the pseudoinverse of matrix A
       implicit none
       real(dp), intent(in) :: A(:,:)
       real(dp), intent(inout) :: Ainv(:,:)
       real(dp), intent(in), optional ::zerotol
     end subroutine pinv_re
  end interface

contains

    subroutine print_mat(A,zerotol)
    !============================================================!
    ! Prints a matrix in a pretty format. Any entry less than    !
    ! zerotol is printed as a zero instead.                      !
    !============================================================!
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
end module linalg
