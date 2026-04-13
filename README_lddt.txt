Primera version de lDDT en Fortran 95
=====================================

Descripcion
-----------
Este programa calcula una version inicial de lDDT entre dos estructuras PDB
de una misma proteina usando solo los atomos CA.

Entradas
--------
1. PDB de referencia
2. PDB del modelo a comparar
3. Cutoff opcional en angstroms (por defecto: 15.0)

Compilacion
-----------
gfortran -std=f95 -O2 mod_types.f95 mod_pdb.f95 mod_match.f95 mod_lddt.f95 mod_output.f95 main.f95 -o lddt.exe

Uso
---
lddt.exe referencia.pdb modelo.pdb
lddt.exe referencia.pdb modelo.pdb 15.0

Salida
------
- Resumen por pantalla
- Archivo lddt_local.dat con score local por residuo

Notas
-----
- Esta version compara residuos por chain + resseq + resname
- Solo usa atomos CA
- No realiza superposicion estructural, porque lDDT usa distancias internas
