"""
Script: filtrado.trimomatic.py
Descripción: Creación del entorno RNA-seq, verificación de Trimmomatic y recorte de calidad de lecturas pareadas (*_R1.fastq.gz / *_R2.fastq.gz).
Autor: Kimberly Naomi Gavilanes Armijos

"""
# <--- EXPLICACION DEL CODIGO PASO A PASO ---> #

# 1. Crear el entorno de Conda llamado rnaseq con trimmomatic, fastqc y multiqc desde conda-forge y bioconda

$ conda create -n rnaseq -c conda-forge -c bioconda trimmomatic fastqc multiqc -y # crea el entorno rnaseq e instala las herramientas aceptando automáticamente (-y)

# 2. Activar el entorno rnaseq y comprobar la versión instalada de Trimmomatic

$ conda activate rnaseq # activa el entorno de trabajo rnaseq
$ trimmomatic -version # muestra la versión de trimmomatic instalada para verificar que el programa responde

# 3. Ir al directorio de trabajo donde se encuentran los archivos FASTQ

$ cd "/home/kimberlygavilanes/Desktop/codigos importantes" # cambia el directorio actual a la carpeta de trabajo (las comillas protegen el espacio en "codigos importantes")

# 4. Crear la carpeta Trimmed para guardar los archivos filtrados

$ mkdir -p Trimmed # crea la carpeta Trimmed sin lanzar error si ya existe

# 5. Recorrer todos los archivos *_R1.fastq.gz y ejecutar Trimmomatic en modo pareado (PE) para cada muestra

$ for r1 in *_R1.fastq.gz; do
    base="${r1%_R1.fastq.gz}"
    r2="${base}_R2.fastq.gz"

    echo "=== Procesando: $base ==="
    trimmomatic PE -threads 2 \
      "$r1" "$r2" \
      "Trimmed/${base}_R1_paired.fq.gz" \
      "Trimmed/${base}_R1_unpaired.fq.gz" \
      "Trimmed/${base}_R2_paired.fq.gz" \
      "Trimmed/${base}_R2_unpaired.fq.gz" \
      LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36
done

# Nota. En el bucle for:
# r1 toma cada archivo que termina en _R1.fastq.gz y base="${r1%_R1.fastq.gz}" extrae el prefijo de la muestra quitando ese sufijo.
# r2 arma el nombre del archivo reverso correspondiente (${base}_R2.fastq.gz).
# echo "=== Procesando: $base ===" imprime en pantalla qué muestra se está procesando en ese momento.
# trimmomatic PE -threads 2 corre el recorte en modo pareado usando 2 hilos (-threads 2).
# Se pasan primero las lecturas de entrada ("$r1" y "$r2") y luego las cuatro salidas en Trimmed/: lecturas pareadas (*_R1_paired.fq.gz, *_R2_paired.fq.gz) y no pareadas/huérfanas (*_R1_unpaired.fq.gz, *_R2_unpaired.fq.gz).
# LEADING:3 y TRAILING:3 recortan bases de baja calidad al inicio y al final; SLIDINGWINDOW:4:15 corta cuando el promedio en ventanas de 4 bases cae bajo 15; MINLEN:36 descarta lecturas que queden por debajo de 36 pb.

# 6. Verificar los archivos generados dentro de Trimmed/

$ ls -lh Trimmed/ # lista los archivos creados en Trimmed/ junto con su tamaño en formato legible
