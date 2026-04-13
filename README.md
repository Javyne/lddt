# lDDT en Fortran 95

## Descripcion general

Este proyecto implementa una primera version del calculo de `lDDT` (`local Distance Difference Test`) en **Fortran 95** para comparar dos estructuras `PDB` de una misma proteina.

La implementacion actual esta pensada como una version inicial, simple y didactica:

- usa solo los atomos `CA` (`alpha carbon`) de cada residuo
- toma una estructura como **referencia**
- toma la otra como **modelo**
- compara distancias internas locales entre residuos equivalentes
- calcula un `lDDT` global y un `lDDT` local por residuo

Una propiedad importante del `lDDT` es que **no requiere superposicion estructural**, porque compara distancias internas dentro de cada estructura.

---

## Objetivo del programa

El objetivo es medir que tan parecida es una estructura proteica respecto de otra, pero enfocandose en la **conservacion local de la geometria**.

En lugar de preguntar si dos proteinas estan orientadas igual en el espacio, el programa pregunta:

- si un residuo tiene ciertos vecinos cercanos en la estructura de referencia
- si esas mismas distancias se conservan en la estructura modelo

Si las distancias locales entre residuos cambian poco, el `lDDT` sera alto.  
Si cambian mucho, el `lDDT` sera bajo.

---

## Estructura del proyecto

El programa esta dividido en modulos para separar responsabilidades y hacer mas clara la logica.

### Archivos fuente

- [mod_types.f95](F:\Proyectos\lddt\mod_types.f95)
- [mod_pdb.f95](F:\Proyectos\lddt\mod_pdb.f95)
- [mod_match.f95](F:\Proyectos\lddt\mod_match.f95)
- [mod_lddt.f95](F:\Proyectos\lddt\mod_lddt.f95)
- [mod_output.f95](F:\Proyectos\lddt\mod_output.f95)
- [main.f95](F:\Proyectos\lddt\main.f95)

---

## Que hace cada archivo

### `mod_types.f95`

Este modulo define los tipos de datos y constantes globales que utiliza el resto del programa.

#### Elementos principales

- `dp`
  Define la precision numerica de doble precision para trabajar con coordenadas y distancias.

- `MAX_RES`
  Define la cantidad maxima de residuos que el programa puede almacenar.

- `type atom_ca`
  Define una estructura de datos para representar un residuo usando su atomo `CA`.

#### Campos del tipo `atom_ca`

- `chain`
  Identificador de cadena.

- `resseq`
  Numero de residuo.

- `resname`
  Nombre del residuo.

- `x, y, z`
  Coordenadas cartesianas del atomo `CA`.

#### Rol dentro del programa

Este archivo actua como base comun. Todos los demas modulos dependen de estas definiciones para representar residuos y manejar datos estructurales.

---

### `mod_pdb.f95`

Este modulo se encarga de leer un archivo `PDB` y extraer la informacion necesaria para el calculo.

#### Subrutina principal

- `read_pdb_ca(filename, atoms, n_atoms)`

#### Que hace

- abre un archivo `PDB`
- lo lee linea por linea
- selecciona solo registros `ATOM`
- dentro de esos registros, toma solo los atomos `CA`
- extrae los datos de interes
- los guarda en un arreglo de tipo `atom_ca`

#### Datos que extrae del PDB

- nombre del residuo
- cadena
- numero de residuo
- coordenadas `x`, `y`, `z`

#### Como funciona

El formato `PDB` usa columnas fijas. Esta rutina lee substrings especificos de cada linea:

- columnas `1:6` para identificar `ATOM`
- columnas `13:16` para el nombre del atomo
- columnas `18:20` para `resname`
- columna `22` para la cadena
- columnas `23:26` para `resseq`
- columnas `31:38`, `39:46`, `47:54` para las coordenadas

#### Validaciones incluidas

- verifica que el archivo pueda abrirse
- ignora lineas cortas o irrelevantes
- detiene la ejecucion si hay errores al leer coordenadas o numeros de residuo
- detiene la ejecucion si se supera `MAX_RES`

#### Rol dentro del programa

Convierte un archivo de texto estructurado en una representacion interna numerica que luego puede usarse para comparar estructuras.

---

### `mod_match.f95`

Este modulo se encarga de emparejar los residuos equivalentes entre la estructura de referencia y la estructura modelo.

#### Subrutina principal

- `match_ca_atoms(atoms1, n1, atoms2, n2, ref_atoms, mod_atoms, n_match)`

#### Que hace

- recibe los residuos `CA` leidos desde ambos PDB
- compara los residuos de ambas listas
- determina cuales son equivalentes
- genera dos arreglos alineados, uno para referencia y otro para modelo

#### Criterio de emparejamiento

Dos residuos se consideran equivalentes si cumplen simultaneamente:

- misma cadena
- mismo numero de residuo
- mismo nombre de residuo

#### Resultado

La salida son dos arreglos:

- `ref_atoms`
- `mod_atoms`

Ambos quedan alineados por indice. Es decir, `ref_atoms(i)` y `mod_atoms(i)` representan el mismo residuo en ambas estructuras.

#### Como funciona

Usa dos bucles anidados:

- recorre cada residuo de la referencia
- busca una coincidencia en la estructura modelo
- cuando la encuentra, guarda ambos residuos y pasa al siguiente

#### Rol dentro del programa

Este paso es clave porque garantiza que las comparaciones posteriores se hagan entre residuos biologicamente equivalentes.

---

### `mod_lddt.f95`

Este modulo contiene el nucleo matematico del programa.

Implementa:

- el calculo de distancias euclideas
- el calculo de `lDDT local`
- el calculo de `lDDT global`

#### Funcion `distance(a, b)`

Calcula la distancia euclidea entre dos residuos representados por sus atomos `CA`.

#### Formula usada

```text
d = sqrt((x1 - x2)^2 + (y1 - y2)^2 + (z1 - z2)^2)
```

#### Rol de esta funcion

Es la operacion elemental del programa, ya que el `lDDT` compara distancias internas entre pares de residuos.

#### Subrutina `compute_lddt(ref_atoms, mod_atoms, n_match, cutoff, lddt_local, lddt_global)`

Esta subrutina implementa el algoritmo principal.

#### Que hace

- toma como referencia la primera estructura
- para cada residuo `i`, busca residuos vecinos `j`
- considera vecino a todo residuo cuya distancia en la referencia sea menor que `cutoff`
- compara esa distancia con la correspondiente distancia en el modelo
- evalua cuanto difieren esas distancias
- asigna un puntaje al par
- promedia los puntajes para obtener `lDDT local`
- promedia los `lDDT local` para obtener `lDDT global`

#### Umbrales usados

Para cada par de residuos validos, se calcula:

```text
delta = |d_ref - d_mod|
```

Luego se evalua si `delta` cumple los siguientes umbrales:

- menor que `0.5 A`
- menor que `1.0 A`
- menor que `2.0 A`
- menor que `4.0 A`

Cada umbral cumplido suma `1`.

Entonces:

- si cumple los 4 umbrales, el par recibe `1.0`
- si cumple 3, recibe `0.75`
- si cumple 2, recibe `0.50`
- si cumple 1, recibe `0.25`
- si no cumple ninguno, recibe `0.0`

Ese valor surge de dividir el numero de umbrales cumplidos por `4`.

#### Calculo de `lDDT local`

Para cada residuo `i`:

- se suman los puntajes de todos sus vecinos validos
- se divide por la cantidad de vecinos

Eso produce el score local de ese residuo.

#### Calculo de `lDDT global`

- se promedian todos los `lDDT local` validos
- si un residuo no tiene vecinos dentro del `cutoff`, se marca con `-1.0` y no se usa en el promedio global

#### Rol dentro del programa

Este modulo traduce la definicion conceptual del `lDDT` en operaciones numericas concretas.

---

### `mod_output.f95`

Este modulo se encarga de mostrar y guardar resultados.

#### Subrutina `print_summary(...)`

Imprime un resumen general del calculo:

- archivo de referencia
- archivo modelo
- cantidad de atomos `CA` leidos en cada estructura
- cantidad de residuos comunes
- cutoff usado
- `lDDT global`

#### Subrutina `write_local_scores(filename, atoms, lddt_local, n_match)`

Genera un archivo de salida con el puntaje local por residuo.

#### Formato de salida

El archivo `lddt_local.dat` contiene:

- cadena
- numero de residuo
- nombre del residuo
- `lDDT local`

#### Rol dentro del programa

Permite que los resultados no queden solo en pantalla, sino tambien almacenados para su posterior analisis.

---

### `main.f95`

Es el programa principal. Coordina toda la ejecucion y conecta todos los modulos.

#### Flujo de trabajo

1. Lee los argumentos de linea de comandos.
2. Toma el archivo PDB de referencia.
3. Toma el archivo PDB del modelo.
4. Lee un cutoff opcional.
5. Si no se especifica cutoff, usa `15.0 A`.
6. Llama a `read_pdb_ca` para ambos archivos.
7. Llama a `match_ca_atoms` para emparejar residuos.
8. Verifica que haya suficientes residuos comunes.
9. Llama a `compute_lddt`.
10. Imprime el resumen.
11. Escribe el archivo `lddt_local.dat`.

#### Rol dentro del programa

Es el punto de entrada del ejecutable. No implementa el algoritmo matematico directamente, pero organiza toda la secuencia de ejecucion.

---

## Flujo completo del programa

El funcionamiento completo del programa puede resumirse asi:

1. El usuario entrega dos archivos `PDB`.
2. El programa lee ambos y extrae solo atomos `CA`.
3. Se identifican los residuos comunes entre ambas estructuras.
4. Se toma la primera estructura como referencia.
5. Para cada residuo, se buscan vecinos cercanos en la referencia.
6. Se comparan las distancias de esos pares en la referencia y en el modelo.
7. Se calcula un score local por residuo.
8. Se calcula un score global para toda la proteina.
9. Se imprime el resultado y se guarda un archivo con puntajes locales.

---

## Explicacion detallada del algoritmo `lDDT`

### 1. Representacion simplificada de la proteina

En esta primera version, cada residuo se representa solo por el atomo `CA`.

Eso significa que:

- un residuo equivale a un punto en el espacio 3D
- la proteina se trata como una lista ordenada de puntos

Esta simplificacion es util para validar la logica del algoritmo antes de extenderlo a todos los atomos pesados.

---

### 2. Seleccion de vecinos locales

Para cada residuo `i`, el programa evalua todos los residuos `j`.

Un residuo `j` se considera vecino local de `i` si:

```text
d_ref(i,j) < cutoff
```

donde:

- `d_ref(i,j)` es la distancia entre `i` y `j` en la estructura de referencia
- `cutoff` es un radio de vecindad, por defecto `15.0 A`

Esta etapa define el entorno local de cada residuo.

---

### 3. Comparacion de distancias

Una vez identificado un par valido `(i,j)`, el programa calcula:

- `d_ref(i,j)` en la estructura de referencia
- `d_mod(i,j)` en la estructura modelo

Luego calcula:

```text
delta = |d_ref(i,j) - d_mod(i,j)|
```

Si `delta` es pequeño, quiere decir que la geometria local se conserva bien.

---

### 4. Sistema de puntajes por umbrales

En lugar de usar una sola tolerancia, el `lDDT` evalua varios niveles de error.

Para cada par se verifica si `delta` es menor que:

- `0.5 A`
- `1.0 A`
- `2.0 A`
- `4.0 A`

Cada condicion cumplida suma un punto. El total se divide por 4.

Esto permite obtener un score gradual y robusto.

---

### 5. Promedio local

Para un residuo dado:

- se suman todos los scores de sus pares validos
- se divide por el numero de vecinos

Ese valor es su `lDDT local`.

Este score indica cuanto se conserva el entorno estructural inmediato de ese residuo.

---

### 6. Promedio global

Despues:

- se toman todos los residuos con `lDDT local` valido
- se promedian sus valores

El resultado es el `lDDT global` de la estructura modelo respecto de la referencia.

---

## Significado del resultado

El valor de `lDDT` esta entre `0` y `1`.

- valores cercanos a `1` indican alta similitud local
- valores intermedios indican cambios moderados
- valores bajos indican perdida de la geometria local

Desde el punto de vista biologico, el `lDDT` refleja que tan bien conserva una estructura modelo las relaciones espaciales locales observadas en la referencia.

---

## Compilacion

Para compilar el programa con `gfortran`:

```bash
gfortran -std=f95 -O2 mod_types.f95 mod_pdb.f95 mod_match.f95 mod_lddt.f95 mod_output.f95 main.f95 -o lddt.exe
```

Si se compila modulo por modulo:

```bash
gfortran -c mod_types.f95 mod_pdb.f95 mod_match.f95 mod_lddt.f95 mod_output.f95
gfortran mod_types.o mod_pdb.o mod_match.o mod_lddt.o mod_output.o main.f95 -o lddt.exe
```

---

## Ejecucion

Ejemplo de uso:

```bash
./lddt.exe 5cha_ref.pdb 5cha.pdb
```

Con cutoff explicito:

```bash
./lddt.exe 5cha_ref.pdb 5cha.pdb 15.0
```

---

## Salidas del programa

### Salida por pantalla

El programa imprime un resumen con:

- nombre del PDB de referencia
- nombre del PDB modelo
- cantidad de atomos `CA` leidos
- cantidad de residuos comunes
- cutoff utilizado
- `lDDT global`

### Archivo `lddt_local.dat`

Genera un archivo de texto con el score local por residuo.

Formato:

```text
# chain resseq resname lddt_local
A      1 MET   0.98230
A      2 GLY   0.95000
...
```

---

## Ventajas de esta implementacion

- esta dividida en modulos claros
- es facil de entender y explicar
- separa lectura, emparejamiento, calculo y salida
- es una buena base para extender a todos los atomos
- permite validar rapidamente el algoritmo con estructuras reales

---

## Limitaciones actuales

Esta es una primera version y tiene varias simplificaciones:

- usa solo atomos `CA`
- no considera todos los atomos pesados
- no maneja casos complejos del formato `PDB`, como:
  - `altLoc`
  - inserciones
  - residuos no estandar
- asume que la numeracion de residuos es consistente entre ambos archivos
- usa un tamano maximo fijo definido por `MAX_RES`
- el emparejamiento se hace con busqueda simple, no optimizada

Estas decisiones hacen que el codigo sea mas claro y apropiado para una primera implementacion academica.

---

## Posibles mejoras futuras

- extender el calculo a todos los atomos pesados
- calcular `lDDT` por residuo promediando varios atomos
- soportar multiples cadenas de manera mas robusta
- manejar residuos faltantes o numeraciones complejas
- agregar mas validaciones del formato `PDB`
- optimizar la busqueda de coincidencias entre residuos
- exportar resultados en formatos mas faciles de analizar

---

## Resumen conceptual corto

Este programa toma dos archivos `PDB` de la misma proteina, extrae los atomos `CA`, empareja residuos equivalentes entre ambas estructuras y compara distancias internas locales. A partir de esas diferencias calcula un `lDDT local` por residuo y un `lDDT global`, que indican que tan bien se conserva la geometria local de la estructura modelo respecto de la referencia.
