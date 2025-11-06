program test_sort_cart
  use common, only: get_sort_index
  use basis,  only: get_nsubshells, molden_cart_labels, gamess_cart_labels, pyscf_cart_labels

  logical, parameter   :: is_cart=.true.
  integer, parameter   :: len_label=len(molden_cart_labels)
  integer, parameter   :: maxshell=size(molden_cart_labels,2)
  integer, parameter   :: maxcart=size(molden_cart_labels,1)

  character(25)        :: fmtstr1,fmtstr2

  fmtstr1=''
  write(fmtstr1(1:16),'(A)') "(A2,I4,1x,"
  write(fmtstr1(16:),'(I0,A)') maxcart, "(A5,1x))"

  fmtstr2=''
  write(fmtstr2(1:16),'(A)') "(A2,I4,1x,A9,1x,"
  write(fmtstr2(16:),'(I0,A)') maxcart, "(A5,1x))"

  print *, 'Defined orderings'
  print *, 'MOLDEN'
  call write_order_arr(molden_cart_labels,is_cart)
  print *, 'PySCF'
  call write_order_arr(pyscf_cart_labels,is_cart)
  print *, 'GAMESS'
  call write_order_arr(gamess_cart_labels,is_cart)

  print *, ' '
  print *, ' '

  print *, 'Molden -> PySCF'
  call get_sorted_orbs(molden_cart_labels,pyscf_cart_labels)
  print *, ' '

  print *, 'Molden -> GAMESS'
  call get_sorted_orbs(molden_cart_labels,gamess_cart_labels)
  print *, ' '

contains

  subroutine write_order_arr(arr,is_cart)
    implicit none
    character(len=*), intent(in) :: arr(:,:)
    logical, intent(in) :: is_cart

    integer :: iangmom,nsubsh

    do iangmom=1,maxshell
       nsubsh=get_nsubshells(iangmom-1,is_cart)
       print fmtstr1, "l=", iangmom-1, arr(1:nsubsh,iangmom)
    end do
  end subroutine write_order_arr

  subroutine get_sorted_orbs(srcorder,outorder)
    implicit none
    character(len=len_label), intent(in) :: srcorder(maxcart,maxshell)
    character(len=len_label), intent(in) :: outorder(maxcart,maxshell)

    integer, allocatable :: indx(:)
    character(len_label) :: sorted_labels(maxcart,maxshell)
    integer              :: iangmom,ncart,l

    sorted_labels=repeat(' ',len_label)

    do iangmom=1,maxshell
       l=iangmom-1
       ncart = get_nsubshells(l,is_cart=is_cart)
       indx = get_sort_index(ncart,len_label,srcorder(1:ncart,iangmom),outorder(1:ncart,iangmom))
       sorted_labels(1:ncart,iangmom) = srcorder(indx,iangmom)

       print fmtstr2, 'l=', l, 'expected=', outorder(1:ncart,iangmom)
       print fmtstr2, 'l=', l, 'obtained=', sorted_labels(1:ncart,iangmom)

       if (.not. all(outorder(1:ncart,iangmom) == sorted_labels(1:ncart,iangmom)) ) then
          print *, 'ERROR: Order does not match for l=', l
       end if
       deallocate(indx)
    end do

  end subroutine get_sorted_orbs
end program test_sort_cart
