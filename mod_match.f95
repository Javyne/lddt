module mod_match
  use mod_types
  implicit none

contains

  subroutine match_ca_atoms(atoms1, n1, atoms2, n2, ref_atoms, mod_atoms, n_match)
    type(atom_ca), intent(in) :: atoms1(MAX_RES)
    type(atom_ca), intent(in) :: atoms2(MAX_RES)
    type(atom_ca), intent(out) :: ref_atoms(MAX_RES)
    type(atom_ca), intent(out) :: mod_atoms(MAX_RES)
    integer, intent(in) :: n1
    integer, intent(in) :: n2
    integer, intent(out) :: n_match

    integer :: i
    integer :: j

    n_match = 0

    do i = 1, n1
       do j = 1, n2
          if (atoms1(i)%chain == atoms2(j)%chain .and. &
              atoms1(i)%resseq == atoms2(j)%resseq .and. &
              atoms1(i)%resname == atoms2(j)%resname) then
             n_match = n_match + 1
             ref_atoms(n_match) = atoms1(i)
             mod_atoms(n_match) = atoms2(j)
             exit
          end if
       end do
    end do
  end subroutine match_ca_atoms

end module mod_match
