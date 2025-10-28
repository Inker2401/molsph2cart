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
!                        B A S I S                            !
! This module handles transformation between Cartesian and    !
! spherical GTOs, defining the necessary transformation       !
! matrices.                                                   !
! The implicit order used in the basis transformation matrices!
! is the order defined for the Molden file at:                !
! https://www.theochem.ru.nl/molden/molden_format.html        !
!                                                             !
! NB: This module defines matrices based on the convention    !
! that the s and p shell normalisation factors are done at    !
! integration time such that s and p shells are IDENTICAL     !
! in Cartesian and spherical functions.                       !
!-------------------------------------------------------------!
!              Author: Visagan Ravindran                      !
!=============================================================!
module basis
  use common, only: dp, abort
  implicit none

contains

  integer function get_nsubshells(l,is_cart)
    !============================================================!
    ! Gets the number of subshells for a given angular momentum  !
    !------------------------------------------------------------!
    ! Arguments                                                  !
    ! l (in) :: orbital angular momentum                         !
    ! is_cart (in) :: have Cartesian or spherical GTOs?          !
    !============================================================!
    implicit none
    integer,  intent(in) :: l
    logical,  intent(in) :: is_cart

    if (is_cart) then ! Cartesian GTOs
       get_nsubshells = (l+1)*(l+2)/2
    else ! Spherical GTOs
       get_nsubshells = 2*l+1
    end if
  end function get_nsubshells

  subroutine cart2sph(l,T)
    !============================================================!
    ! Obtains the transformation matrix from Cartesian to        !
    ! spherical GTOs for a given angular momentum l.             !
    !------------------------------------------------------------!
    ! Arguments                                                  !
    ! l (in) :: orbital angular momentum                         !
    ! T (out) :: transformation matrix                           !
    !============================================================!
    use common, only: pi
    implicit none
    integer, intent(in) :: l
    real(dp),intent(out), allocatable :: T(:,:)

    real(dp) :: prefactor,kappa,eta,delta
    integer  :: ncart, nsph
    integer  :: stat

    ncart=get_nsubshells(l,is_cart=.true.)
    nsph=get_nsubshells(l,is_cart=.false.)

    allocate(T(nsph,ncart),stat=stat)
    if (stat/=0) call abort('Error in cart2sph: Failed to allocate transformation matrix')

    T=0.0_dp

    select case(l)
    case(0) ! s shell
       T(1,1) = 1.0_dp
    case(1) ! p shell
       T(1,1) = 1.0_dp; T(2,2) = 1.0_dp; T(3,3) = 1.0_dp
    ! Jetzt werden andere Saiten aufgezogen!
    case(2) ! d shell
       kappa=sqrt(3.0_dp) ; prefactor=sqrt(15.0_dp/4.0_dp/pi)
       T(1,1:3)=[-1.0_dp/(2*kappa), -1.0_dp/(2*kappa), 1.0_dp/kappa]
       T(2,5)=1.0_dp
       T(3,6)=1.0_dp
       T(4,1:2)=[0.5_dp, -0.5_dp]
       T(5,4)=1.0_dp

       T = T*prefactor

    case(3) ! f shell
       kappa=-sqrt(3.0_dp/2.0_dp); eta=sqrt(15.0_dp); delta=sqrt(5.0_dp/2.0_dp)
       prefactor=sqrt(7.0_dp/pi)/4.0_dp

       T(1,3) = 2.0_dp ; T(1,6) = -3.0_dp ; T(1,9) = -3.0_dp
       T(2,1) = kappa; T(2,4) = kappa; T(2,7) = -4.0_dp*kappa
       T(3,2) = kappa; T(3,5) = kappa; T(3,8) = -4.0_dp*kappa
       T(4,6) = eta; T(4,9) = -eta;
       T(5,10) = 2.0_dp*eta;
       T(6,1) = delta; T(6,4) = -3.0_dp*delta;
       T(7,2) = -delta; T(7,5) = 3.0_dp*delta;

       T = T*prefactor
    case default
       call abort('Error in cart2sph: Unsupported angular momentum.')
    end select
  end subroutine cart2sph

  subroutine sph2cart(l,T,analytic)
    !============================================================!
    ! Obtains the transformation matrix from spherical to        !
    ! Cartesian GTOs for a given angular momentum l.             !
    !------------------------------------------------------------!
    ! Arguments                                                  !
    ! l (in) :: orbital angular momentum                         !
    ! T (out) :: transformation matrix                           !
    !============================================================!
    use common, only: pi
    use linalg, only: pinv
    implicit none
    integer, intent(in) :: l
    real(dp),intent(out), allocatable :: T(:,:)
    logical, intent(in), optional :: analytic

    real(dp), allocatable :: S(:,:) ! cart2sph if doing numerical inverse

    real(dp) :: prefactor,kappa,eta,delta
    integer  :: ncart, nsph

    logical  :: l_analytic
    integer  :: stat


    l_analytic=.true.
    if (present(analytic)) l_analytic=analytic

    ncart=get_nsubshells(l,is_cart=.true.)
    nsph=get_nsubshells(l,is_cart=.false.)

    allocate(T(ncart,nsph),stat=stat)
    if(stat/=0) call abort('Error in sph2cart: Failed to allocate transformation matrix.')

    if (.not.analytic) then ! numerical pseudoinverse
       call cart2sph(l,S)
       call pinv(S,T)
    else ! analytic inverse
       T=0.0_dp
       select case(l)
       case(0) ! s shell
          T(1,1) = 1.0_dp
       case(1) ! p shell
          T(1,1) = 1.0_dp; T(2,2) = 1.0_dp; T(3,3) = 1.0_dp
       ! Jetzt werden andere Saiten aufgezogen!
       case(2) ! d shell
          prefactor = sqrt(4.0_dp*pi/15.0_dp)
          kappa = sqrt(3.0_dp)
          T(1:3,1) = [-kappa/3.0_dp,-kappa/3.0_dp,2.0_dp*kappa/3.0_dp]
          T(5,2) = 1.0_dp
          T(6,3) = 1.0_dp
          T(1:2,4) = [1.0_dp, -1.0_dp];
          T(4,5) = 1.0_dp
          T = prefactor * T

       case(3) ! f shell
          prefactor = sqrt(pi/7.0_dp)
          kappa = -sqrt(3.0_dp/2.0_dp); eta = sqrt(15.0_dp); delta = sqrt(5.0_dp/2.0_dp)

          T(1,2) = 3.0_dp/(11.0_dp*kappa) ; T(1,6) = 5.0_dp/(11.0_dp*delta)
          T(2,3) = 3.0_dp/(11.0_dp*kappa) ; T(2,7) = -5.0_dp/(11.0_dp*delta)
          T(3,1) = 4.0_dp/11.0_dp
          T(4,2) = 1.0_dp/(11.0_dp*kappa) ; T(4,6) = -13.0_dp/(11.0_dp*delta)
          T(5,3) = 1.0_dp/(11.0_dp*kappa) ; T(5,7) = 13.0_dp/(11.0_dp*delta)
          T(6,1) = -6.0_dp/11.0_dp ; T(6,4) = 2.0_dp/eta
          T(7,2) = -10.0_dp/(11.0_dp*kappa) ; T(7,6) = -2.0_dp/(11.0_dp*delta)
          T(8,3) = -10.0_dp/(11.0_dp*kappa) ; T(8,7) = 2.0_dp/(11.0_dp*delta)
          T(9,1) = -6.0_dp/11.0_dp ; T(9,4) = -2.0_dp/eta
          T(10,5) = 2.0_dp/eta

          T = prefactor * T
       case default
          call abort('Error in sph2cart: Unsupported angular momentum.')
       end select
    end if
  end subroutine sph2cart
end module basis
