module mod_pdb
  use mod_types
  implicit none

contains

  subroutine read_pdb_ca(filename, atoms, n_atoms)
    character(len=*), intent(in) :: filename
    type(atom_ca), intent(out) :: atoms(MAX_RES)
    integer, intent(out) :: n_atoms

    character(len=200) :: line
    character(len=6) :: record_name
    character(len=4) :: atom_name
    integer :: ios
    integer :: unit_num

    n_atoms = 0
    unit_num = 10

    open(unit=unit_num, file=filename, status='old', action='read', iostat=ios)
    if (ios /= 0) then
       print *, 'Error: no se pudo abrir el archivo ', trim(filename)
       stop 1
    end if

    do
       read(unit_num, '(A)', iostat=ios) line
       if (ios /= 0) exit

       if (len_trim(line) < 54) cycle

       record_name = line(1:6)
       if (trim(record_name) /= 'ATOM') cycle

       atom_name = line(13:16)
       if (trim(adjustl(atom_name)) /= 'CA') cycle

       if (n_atoms >= MAX_RES) then
          print *, 'Error: se supero MAX_RES al leer ', trim(filename)
          stop 1
       end if

       n_atoms = n_atoms + 1
       atoms(n_atoms)%resname = line(18:20)
       atoms(n_atoms)%chain = line(22:22)
       read(line(23:26), *, iostat=ios) atoms(n_atoms)%resseq
       if (ios /= 0) then
          print *, 'Error leyendo resseq en ', trim(filename)
          stop 1
       end if
       read(line(31:38), *, iostat=ios) atoms(n_atoms)%x
       if (ios /= 0) then
          print *, 'Error leyendo coordenada X en ', trim(filename)
          stop 1
       end if
       read(line(39:46), *, iostat=ios) atoms(n_atoms)%y
       if (ios /= 0) then
          print *, 'Error leyendo coordenada Y en ', trim(filename)
          stop 1
       end if
       read(line(47:54), *, iostat=ios) atoms(n_atoms)%z
       if (ios /= 0) then
          print *, 'Error leyendo coordenada Z en ', trim(filename)
          stop 1
       end if
    end do

    close(unit_num)
  end subroutine read_pdb_ca

end module mod_pdb
