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
  use common, only: dp, max_filepath
  use mo
  implicit none

  character(len=max_filepath) :: molden_file
  type(mo_data)               :: current_data, new_mo
  ! Get command line arguments
  if (command_argument_count()/=1) call print_help()
  call get_command_argument(1,molden_file)
  call mo_molden_read(current_data,trim(adjustl(molden_file)))
  print '(A)', ' '


contains

  subroutine print_help
    implicit none

    print '(A)', ' Usage: molden_sph2cart <moldenfile>'
    print '(A)', ' '
    print '(A)', ' Note that Molden file must contain decontracted basis'
    print '(A)', ' as contracted basis sets are not implemented.'

  end subroutine print_help
end program molsph2cart
