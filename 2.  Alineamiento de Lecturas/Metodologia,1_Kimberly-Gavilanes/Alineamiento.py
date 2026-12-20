"""
Script: alineamiento.salmon.py
Descripción: Paso de cuantificación/alineamiento de lecturas pareadas sobre el transcriptoma de referencia con Salmon.
Autor: Kimberly Naomi Gavilanes Armijos

"""

# <--- EXPLICACION DEL CODIGO PASO A PASO ---> #

# 1. Crear los directorios para almacenar el índice de referencia y los resultados de cuantificación de Salmon

$ mkdir -p Salmon_index Salmon_quant  # <- Se crearon dos directorios: uno para el índice del transcriptoma de referencia y otro para las carpetas de salida por muestra

# 2. Indexar el transcriptoma de referencia para que Salmon pueda ubicar y cuantificar los transcritos

$ salmon index -t transcriptoma.fa.gz -i salmon_index -p 2

# Nota. Salmon requiere construir un índice previo a partir de la secuencia de referencia (transcriptoma) para acelerar la búsqueda y asignación de lecturas.
# salmon index, indica que se construya el índice con Salmon.
# -t transcriptoma.fa.gz, especifica el archivo FASTA del transcriptoma de referencia (ajusta el nombre exacto de tu archivo).
# -i salmon_index, define el directorio/nombre donde se guardará el índice generado.
# -p 2, indica el número de hilos/núcleos que puede usar el proceso.

# 3. Ejecutar Salmon para cuantificar las lecturas pareadas (R1 y R2) de cada muestra

$ for r1 in Trimmed/*_R1_paired.fq.gz; do
    base=$(basename "$r1" _R1_paired.fq.gz)
    r2="Trimmed/${base}_R2_paired.fq.gz"

    salmon quant \
      -i salmon_index \
      -l A \
      -1 "$r1" \
      -2 "$r2" \
      -p 2 \
      --validateMappings \
      -o "Salmon_quant/${base}"
done

# Nota. El bucle recorre las lecturas pareadas y ejecuta Salmon sobre cada muestra (normopeso y obesos2).
# Es importante que los archivos Forward (R1) y Reverse (R2) estén sincronizados/apareados y con igual número de fragmentos para evitar errores o sesgos en el alineamiento/cuantificación.
# -i salmon_index, indica la carpeta del índice construido en el paso anterior.
# -l A, indica que Salmon detecte automáticamente el tipo de librería.
# -1 y -2, especifican las rutas de las lecturas forward (R1) y reverse (R2) de la muestra.
# -p 2, limita el número de hilos utilizados.
# --validateMappings, activa la validación de mapeos para mayor precisión.
# -o "Salmon_quant/${base}", define la carpeta de salida donde se guardará el archivo quant.sf de cada muestra.
