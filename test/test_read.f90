program molsph2cart
  use common, only: dp, max_filepath
  use mo
  implicit none

  character(len=30),parameter :: molden_file='MOLDEN_LiH_01.59_cc-pvtz-decon'
  type(mo_data)               :: current_data, new_mo

  ! Read Molden file
  call mo_molden_read(current_data,trim(adjustl(molden_file)))

  ! Test that we can copy stuff over
  call mo_copy(current_data,new_mo)

  ! Test that we can write the data in molden format
  call mo_molden_write(new_mo,'MOLDEN_test')

  ! Test deallocate
  call mo_deallocate(new_mo)
  call mo_deallocate(current_data)

end program molsph2cart
