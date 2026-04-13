module mod_types
  implicit none

  integer, parameter :: dp = selected_real_kind(15, 300)
  integer, parameter :: MAX_RES = 10000

  type :: atom_ca
     character(len=1) :: chain
     integer :: resseq
     character(len=3) :: resname
     real(dp) :: x
     real(dp) :: y
     real(dp) :: z
  end type atom_ca

end module mod_types
