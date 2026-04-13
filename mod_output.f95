module mod_output
  use mod_types
  implicit none

contains

  subroutine print_summary(pdb_ref, pdb_model, n1, n2, n_match, cutoff, lddt_global)
    character(len=*), intent(in) :: pdb_ref
    character(len=*), intent(in) :: pdb_model
    integer, intent(in) :: n1
    integer, intent(in) :: n2
    integer, intent(in) :: n_match
    real(dp), intent(in) :: cutoff
    real(dp), intent(in) :: lddt_global

    print *, '---------------------------------------------'
    print *, 'Calculo de lDDT (CA-only)'
    print *, 'Referencia : ', trim(pdb_ref)
    print *, 'Modelo     : ', trim(pdb_model)
    print *, 'CA en ref  : ', n1
    print *, 'CA en mod  : ', n2
    print *, 'CA comunes : ', n_match
    print *, 'Cutoff (A) : ', cutoff
    print *, 'lDDT global: ', lddt_global
    print *, '---------------------------------------------'
  end subroutine print_summary

  subroutine write_local_scores(filename, atoms, lddt_local, n_match)
    character(len=*), intent(in) :: filename
    type(atom_ca), intent(in) :: atoms(MAX_RES)
    real(dp), intent(in) :: lddt_local(MAX_RES)
    integer, intent(in) :: n_match

    integer :: i
    integer :: ios
    integer :: unit_num

    unit_num = 20
    open(unit=unit_num, file=filename, status='replace', action='write', iostat=ios)
    if (ios /= 0) then
      print *, 'Advertencia: no se pudo escribir ', trim(filename)
      return
    end if

    write(unit_num, '(A)') '# chain resseq resname lddt_local'
    do i = 1, n_match
      if (lddt_local(i) >= 0.0_dp) then
        write(unit_num, '(A1,1X,I6,1X,A3,1X,F10.5)') &
             atoms(i)%chain, atoms(i)%resseq, atoms(i)%resname, lddt_local(i)
      end if
    end do

    close(unit_num)
  end subroutine write_local_scores

end module mod_output
