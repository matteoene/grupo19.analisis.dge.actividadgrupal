"""
Script: alineamiento.py
Descripción: Paso de Cuantificacion de lecturas por cada gen-Apartado en Python-Descripciòn del codigo.
Autor: Mateo Eliezer Correa Narvàez

"""

# <--- EXPLICACION DEL CODIGO PASO A PASO ---> #

# 1. Se crea el directorio para guardar los resultados del conteo 

$ mkdir -p Cuantificacion/BAM # <- En el directorio BAM se guardaran los archivos de las muestras en formato .bam para la cuantificacion

# 2. El programa Salmon requiere que los archivos .sam o.bam  tengan los alineamientos de forma consecutiva para ello se recurre al programa samtools

$ for i in $(cat muestras.orden.txt); do samtools sort -n  Alineamiento/SAM/$i".sam" -o Cuantificacion/BAM/$i".bam"; done

# Nota. EL programa samtools permite leer, editar y analizar los archivos que estan en formato .sam, .bam e incluso .cram, de esta forma se pueden manipular
# los archivos sin conflictos u errores.

# samtools sort -n, la opcion sort permite ordenar los alineamientos el -n indica que el ordenamiento sea por nombre de las lecturas

# Alineamiento/SAM/$i".sam", indica el input o de donde tomara los archivos .sam 
# -o Cuantificacion/BAM/$i".bam", indica la salida de los archivos ordenados en formato .bam

# 3. Una vez se disponen de los archivos .bam ya ordenados por el nombre de la lectura se puede usar el paquete de salmon para la cuantificacion 
# de cada lectura por cada muestra

$ for i in $(cat muestra.lista.txt); do salmon quant -t Referencia.fasta -l A -a Cuantificacion/BAM/$i".bam" -p 8 -o Cuantificacion/$i; done

# salmon quant, la opcion quant permite que el programa ejecute la cuantificacion de los transcritos 

# -t Referencia.fasta, indica la direccion y nombre del archivo .fasta que se usarà como referencia

# -l A, sirve para que el programa pueda detectar automaticamente las caracteristicas de las lecturas durante el mapeo:
#  tipo de secuenciacion (single-end o paired-end), especificidad de la cadena y en caso de orientacion paired-end indica 
# como se alinean las lecturasentre si

# -a Cuantificacion/BAM/$i."bam", es la ruta de donde tomarà los archivos del alineamiento en este caso los de formato .bam

# -o Cuantificacion/$i, es la ruta de salida de los directorios con la informacion del conteo por cada muestra 
