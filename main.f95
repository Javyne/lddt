program lddt_main
  use mod_types
  use mod_pdb
  use mod_match
  use mod_lddt
  use mod_output
  implicit none

  character(len=256) :: pdb_ref
  character(len=256) :: pdb_model
  character(len=256) :: cutoff_arg
  type(atom_ca) :: atoms_ref(MAX_RES)
  type(atom_ca) :: atoms_model(MAX_RES)
  type(atom_ca) :: matched_ref(MAX_RES)
  type(atom_ca) :: matched_model(MAX_RES)
  real(dp) :: lddt_local(MAX_RES)
  real(dp) :: lddt_global
  real(dp) :: cutoff
  integer :: n_ref
  integer :: n_model
  integer :: n_match
  integer :: nargs
  integer :: ios

  nargs = command_argument_count()
  if (nargs < 2) then
    print *, 'Uso: lddt.exe referencia.pdb modelo.pdb [cutoff]'
    stop 1
  end if

  call get_command_argument(1, pdb_ref)
  call get_command_argument(2, pdb_model)

  cutoff = 15.0_dp
  if (nargs >= 3) then
    call get_command_argument(3, cutoff_arg)
    read(cutoff_arg, *, iostat=ios) cutoff
    if (ios /= 0) then
      print *, 'Error: cutoff invalido'
      stop 1
    end if
  end if

  call read_pdb_ca(trim(pdb_ref), atoms_ref, n_ref)
  call read_pdb_ca(trim(pdb_model), atoms_model, n_model)

  call match_ca_atoms(atoms_ref, n_ref, atoms_model, n_model, matched_ref, matched_model, n_match)

  if (n_match < 2) then
    print *, 'Error: no hay suficientes residuos CA comunes para calcular lDDT'
    stop 1
  end if

  call compute_lddt(matched_ref, matched_model, n_match, cutoff, lddt_local, lddt_global)
  call print_summary(trim(pdb_ref), trim(pdb_model), n_ref, n_model, n_match, cutoff, lddt_global)
  call write_local_scores('lddt_local.dat', matched_ref, lddt_local, n_match)

  print *, 'Archivo de salida local: lddt_local.dat'
end program lddt_main
