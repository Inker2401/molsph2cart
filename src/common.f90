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
!                       C O M M O N                           !
! This module contains some useful utilty functions and       !
! definitions of constants that are used throughout the rest  !
! of the program.                                             !
!-------------------------------------------------------------!
!              Author: Visagan Ravindran                      !
!=============================================================!
module common
  use iso_fortran_env, only : real64, error_unit
  implicit none
  integer, parameter :: dp=real64
  integer, parameter :: stderr=error_unit
  integer, parameter :: max_filepath=300
  real(dp),parameter :: pi=acos(-1.0_dp)

  integer, parameter, private :: lower_a=ichar('a')
  integer, parameter, private :: lower_z=ichar('z')
  integer, parameter, private :: upper_a=ichar('A')
  integer, parameter, private :: upper_z=ichar('Z')

  integer, parameter, private :: maxunit=100

  interface get_sort_index
     module procedure :: get_sort_index_char
  end interface get_sort_index
  private :: get_sort_index_char
contains

  subroutine abort(msg)
    !============================================================!
    ! Writes an error message to STDERR and halts execution.     !
    !------------------------------------------------------------!
    ! Arguments                                                  !
    ! msg(in) :: error message to write to STDERR                !
    !============================================================!
    implicit none
    character(len=*), intent(in) :: msg
    write(stderr,*) trim(msg)
    stop 1
  end subroutine abort

  function uppercase(str) result(upper_str)
    !============================================================!
    ! Convert an input string from lower case to upper case      !
    ! including the use of some non-ASCII characters from        !
    ! that may arise in the following languages:                 !
    ! German - umlauts and scharfes S                            !
    ! French - acute, grave and circumflex accents and cedilla   !
    ! Spanish - acute accents and eñe                            !
    !------------------------------------------------------------!
    ! Arguments                                                  !
    ! str(in) :: the string to turn into upper case              !
    !============================================================!
    implicit none
    character(len=*), intent(in)    :: str
    character(len(str)) :: upper_str

    integer, parameter :: letter_shift=upper_a-lower_a ! shift for lower to upper case
    integer :: i, ic

    do i=1, len(str)
       ic = ichar(str(i:i))
       ! If lower case, convert to upper case
       if (ic>=lower_a .and. ic<=lower_z) then
          upper_str(i:i) = char(ic+letter_shift)
       else
          upper_str(i:i) = str(i:i)
       end if
    end do

    ! Check for non-ASCII characters (note each is 2 bytes, thus 2 standard characters)
    do i=1, len(upper_str)-1
       select case(upper_str(i:i+1))
          ! German umlauts and scharfes S
       case('ä')
          upper_str(i:i+1)='Ä'
       case('ö')
          upper_str(i:i+1)='Ö'
       case('ü')
          upper_str(i:i+1)='Ü'
       case('ß')
          upper_str(i:i+1)='ẞ'
          ! Acute accents
       case('á')
          upper_str(i:i+1)='Á'
       case('é')
          upper_str(i:i+1)='É'
       case('í')
          upper_str(i:i+1)='Í'
       case('ó')
          upper_str(i:i+1)='Ó'
       case('ú')
          upper_str(i:i+1)='Ú'
          ! Grave accents
       case('à')
          upper_str(i:i+1)='À'
       case('è')
          upper_str(i:i+1)='È'
       case('ì')
          upper_str(i:i+1)='Ì'
       case('ò')
          upper_str(i:i+1)='Ò'
       case('ù')
          upper_str(i:i+1)='Ù'
          ! Cedilla
       case('ç')
          upper_str(i:i+1)='Ç'
          ! Circumflex accents
       case('â')
          upper_str(i:i+1)='Â'
       case('ê')
          upper_str(i:i+1)='Ê'
       case('î')
          upper_str(i:i+1)='Î'
       case('ô')
          upper_str(i:i+1)='Ô'
       case('û')
          upper_str(i:i+1)='Û'
          ! Spanish eñe
       case('ñ')
          upper_str(i:i+1)='Ñ'
       end select
    end do
  end function uppercase

  function lowercase(str) result(lower_str)
    !============================================================!
    ! Convert an input string from upper case to lower case      !
    ! including the use of some non-ASCII characters from        !
    ! that may arise in the following languages:                 !
    ! German - umlauts and scharfes S                            !
    ! French - acute, grave and circumflex accents and cedilla   !
    ! Spanish - acute accents and eñe                            !
    !------------------------------------------------------------!
    ! Arguments                                                  !
    ! str(in) :: the string to turn into lower case              !
    !============================================================!
    implicit none
    character(len=*), intent(in)    :: str
    character(len(str)) :: lower_str

    integer, parameter :: letter_shift=lower_a-upper_a ! shift for upper to lower case
    integer :: i, ic

    do i=1, len(str)
       ic = ichar(str(i:i))
       ! If upper case, convert to lower case
       if (ic>=upper_a .and. ic<=upper_z) then
          lower_str(i:i) = char(ic+letter_shift)
       else
          lower_str(i:i) = str(i:i)
       end if
    end do

    ! Check for non-ASCII characters (note each is 2 bytes, thus 2 standard characters)
    do i=1, len(lower_str)-1
       select case(lower_str(i:i+1))
          ! German umlauts and scharfes S
       case('Ä')
          lower_str(i:i+1)='ä'
       case('Ö')
          lower_str(i:i+1)='ö'
       case('Ü')
          lower_str(i:i+1)='ü'
       case('ẞ')
          lower_str(i:i+1)='ß'
          ! Acute accents
       case('Á')
          lower_str(i:i+1)='á'
       case('É')
          lower_str(i:i+1)='é'
       case('Í')
          lower_str(i:i+1)='í'
       case('Ó')
          lower_str(i:i+1)='ó'
       case('Ú')
          lower_str(i:i+1)='ú'
          ! Grave accents
       case('À')
          lower_str(i:i+1)='à'
       case('È')
          lower_str(i:i+1)='è'
       case('Ì')
          lower_str(i:i+1)='ì'
       case('Ò')
          lower_str(i:i+1)='ò'
       case('Ù')
          lower_str(i:i+1)='ù'
          ! Cedilla
       case('Ç')
          lower_str(i:i+1)='ç'
          ! Circumflex accents
       case('Â')
          lower_str(i:i+1)='â'
       case('Ê')
          lower_str(i:i+1)='ê'
       case('Î')
          lower_str(i:i+1)='î'
       case('Ô')
          lower_str(i:i+1)='ô'
       case('Û')
          lower_str(i:i+1)='û'
          ! Spanish eñe
       case('Ñ')
          lower_str(i:i+1)='ñ'
       end select
    end do
  end function lowercase

  subroutine get_fileunit(unit)
    !============================================================!
    ! Obtain an available/free file unit.                        !
    !------------------------------------------------------------!
    ! Arguments                                                  !
    ! str(in) :: the file unit                                   !
    !============================================================!
    implicit none
    integer, intent(out) :: unit

    logical :: opened

    unit=20 ; opened=.true.
    do while(opened)
       inquire(unit=unit,opened=opened)
       if (opened) unit=unit+1
       if (unit>maxunit) call abort('Error in get_fileunit: Exceed maxunit, increase it or close some files!')
    end do
  end subroutine get_fileunit

  function get_sort_index_char(nelem,charlen,arr1,arr2)
    !============================================================!
    ! Returns the indices that sort arr1 according to arr2       !
    ! i.e. the indices that give the slice for arr1 to equal arr2!
    ! NB: This assumes there are no duplicate entries.           !
    !------------------------------------------------------------!
    ! Arguments                                                  !
    ! nelem(in):: number of elements in arr1 (and arr2)          !
    ! charlen(in):: length of characters in arr1 (and arr2)      !
    ! arr1(in) :: array to sort                                  !
    ! arr2(in) :: sorting array                                  !
    !------------------------------------------------------------!
    ! Necessary Conditions                                       !
    ! Both arrays must have the same size and character length   !
    !============================================================!
    implicit none
    integer,            intent(in) :: nelem
    integer,            intent(in) :: charlen
    character(charlen), intent(in) :: arr1(nelem)
    character(charlen), intent(in) :: arr2(nelem)
    integer,      dimension(nelem) :: get_sort_index_char
    integer :: i,j

    do i=1,nelem
       do j=1,nelem
          if (arr2(i)==arr1(j)) then
             get_sort_index_char(i)=j
             ! If found match, then exit and continue to next element
             exit
          end if
       end do
    end do

  end function get_sort_index_char
end module common
