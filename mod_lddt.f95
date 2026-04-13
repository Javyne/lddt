module mod_lddt
  use mod_types
  implicit none

contains

  real(dp) function distance(a, b)
    type(atom_ca), intent(in) :: a
    type(atom_ca), intent(in) :: b

    distance = sqrt((a%x - b%x)**2 + (a%y - b%y)**2 + (a%z - b%z)**2)
  end function distance

  subroutine compute_lddt(ref_atoms, mod_atoms, n_match, cutoff, lddt_local, lddt_global)
    type(atom_ca), intent(in) :: ref_atoms(MAX_RES)
    type(atom_ca), intent(in) :: mod_atoms(MAX_RES)
    integer, intent(in) :: n_match
    real(dp), intent(in) :: cutoff
    real(dp), intent(out) :: lddt_local(MAX_RES)
    real(dp), intent(out) :: lddt_global

    integer :: i
    integer :: j
    integer :: n_neighbors
    integer :: n_valid
    real(dp) :: d_ref
    real(dp) :: d_mod
    real(dp) :: delta
    real(dp) :: pair_score
    real(dp) :: sum_local
    real(dp) :: sum_global

    sum_global = 0.0_dp
    n_valid = 0

    do i = 1, n_match
      sum_local = 0.0_dp
      n_neighbors = 0

      do j = 1, n_match
        if (i == j) cycle

        d_ref = distance(ref_atoms(i), ref_atoms(j))
        if (d_ref >= cutoff) cycle

        d_mod = distance(mod_atoms(i), mod_atoms(j))
        delta = abs(d_ref - d_mod)

        pair_score = 0.0_dp
        if (delta < 0.5_dp) pair_score = pair_score + 1.0_dp
        if (delta < 1.0_dp) pair_score = pair_score + 1.0_dp
        if (delta < 2.0_dp) pair_score = pair_score + 1.0_dp
        if (delta < 4.0_dp) pair_score = pair_score + 1.0_dp
        pair_score = pair_score / 4.0_dp

        sum_local = sum_local + pair_score
        n_neighbors = n_neighbors + 1
      end do

      if (n_neighbors > 0) then
        lddt_local(i) = sum_local / real(n_neighbors, dp)
        sum_global = sum_global + lddt_local(i)
        n_valid = n_valid + 1
      else
        lddt_local(i) = -1.0_dp
      end if
    end do

    if (n_valid > 0) then
      lddt_global = sum_global / real(n_valid, dp)
    else
      lddt_global = -1.0_dp
    end if
  end subroutine compute_lddt

end module mod_lddt
