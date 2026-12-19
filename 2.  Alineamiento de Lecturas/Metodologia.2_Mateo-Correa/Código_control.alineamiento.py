  GNU nano 8.7.1                                                      Quality/control.calidad.py                                                                
"""
Script: alineamiento.py
Descripción: Paso de Alineamiento de lecturas en la secuencia de referencia-Descripciòn del codigo.
Autor: Mateo Eliezer Correa Narvàez

"""

# <--- EXPLICACION DEL CODIGO PASO A PASO ---> #

# 1. Crear los directorios para almacenar los resultados del alineamiento

$ mkdir -p Alineamiento/Index Alineamiento/SAM  # <- Se crearon dos directorios uno para el Index de la secuencia de referencia y otra para los resultados en formato .sam

# 2. Se usara el programa bowtie2 por lo que se requiere de indexar el trascriptoma de referencia para el alineamiento.

$ bowtie2-build -f Referencia.fasta Alineamiento/Index/Referencia.index

# Nota. El programa requiere de indexar la secuencia de referencia para poder facilitar la busqueda de concordancias entre las lecturas de las muestras y la 
# propia referencia, para eso se construye un index "dividiendo" la secuencia de referencia en regiones.

# bowtie2-build, indica que se construya el index con el programa bowtie2
# -f, indica el formato del archivo de referencia en este caso es .fasta aunque el programa puede recibir archivos en formato .fasta.gz, .gtf, .tsv 
# Referencia.fasta, es el transcriptoma de referencia
# Alineamiento/Index/Referencia.index, especifica el directorio de salida y el nombre del archivo.

# Importante: Bowtie2 trabaja bien para alineamiento de secuencias/lecturas en un trasncriptoma de referencia, no reconoce intrones y exones por lo que 
# en caso de tener archivos de genomas de referencia es conveniente usar otros programas.

# 3.  Ejecutar el programa para el alineamiento

$ for i in $(cat muestras.lista.txt); do bowtie2 -x Alineamiento/Index/Referencia.index -1 Fastqs/$i*R1* -2 Fastqs/$i*R2* -p 4 -S Alineamiento/SAM/$i".sam"; done 
 
# Nota. El programa hace un alineamiento completo sobre la secuencia de referencia, por ende se espera que los archivos de lecturas Forward y Reverse esten
# apareados, que tengan el mismo numero de lecturas, de lo contrario darà error, en el caso de las muestras del grupo Obesos2 pasa esto y toca reajustar
# las lecturas

# -x Alineamiento/Index/Referencia.index, el programa al construir el index de la referencia se crean 6 archivos por lo que se requiere especificar el
# directorio /Referencia.index hace que busque todos los archivos que tengan ese nombre

# -1 Fastqs/$i*R1*, especifica donde tomar las lecturas forward (R1) que coincidan con los nombres guardados en la variable i

# -2 Fastqs/$i*R2*, especifica donde tomar las lecturas reverse (R2) que coincidan con los nombres guardados en la variable i

# -p 4, indica el numero de hilos que puede usar como maximo para no saturar la memoria del sistema

# -S Alineamiento/SAM/$i".sam", este indica la salida de los archivos en formato .sam y con los nombres de las muestras

# Informe de resultados del alineamiento: tres muestras, las correspondientes a Obesos2, no se lograron alinear a la referencia debido a discrepancias entre 
# los pares de lecturas entre R1 y R2:

Error, fewer reads in file specified with -1 than in file specified with -2. Last successfully parsed mate: @NM_144624.2_3_5/2.
terminate called after throwing an instance of 'int'
Aborted (core dumped)
(ERR): bowtie2-align exited with value 134
Error, fewer reads in file specified with -1 than in file specified with -2. Last successfully parsed mate: @NM_144624.2_2_3/2.
terminate called after throwing an instance of 'int'
Aborted (core dumped)
(ERR): bowtie2-align exited with value 134
Error, fewer reads in file specified with -1 than in file specified with -2. Last successfully parsed mate: @NM_175866.5_2_5/2.
terminate called after throwing an instance of 'int'
Aborted (core dumped)
(ERR): bowtie2-align exited with value 134

# Las muestras del grupo Normopeso lograron alinearse con un porcentaje > 98%:

1320 reads; of these:
  1320 (100.00%) were paired; of these:
    1149 (87.05%) aligned concordantly 0 times
    26 (1.97%) aligned concordantly exactly 1 time
    145 (10.98%) aligned concordantly >1 times
    ----
    1149 pairs aligned concordantly 0 times; of these:
      41 (3.57%) aligned discordantly 1 time
    ----
    1108 pairs aligned 0 times concordantly or discordantly; of these:
      2216 mates make up the pairs; of these:
        3 (0.14%) aligned 0 times
        181 (8.17%) aligned exactly 1 time
        2032 (91.70%) aligned >1 times
99.89% overall alignment rate

1328 reads; of these:
  1328 (100.00%) were paired; of these:
    1119 (84.26%) aligned concordantly 0 times
    19 (1.43%) aligned concordantly exactly 1 time
    190 (14.31%) aligned concordantly >1 times
    ----
    1119 pairs aligned concordantly 0 times; of these:
      50 (4.47%) aligned discordantly 1 time
    ----
    1069 pairs aligned 0 times concordantly or discordantly; of these:
      2138 mates make up the pairs; of these:
        3 (0.14%) aligned 0 times
        206 (9.64%) aligned exactly 1 time
        1929 (90.22%) aligned >1 times
99.89% overall alignment rate

1328 reads; of these:
  1328 (100.00%) were paired; of these:
    1123 (84.56%) aligned concordantly 0 times
    20 (1.51%) aligned concordantly exactly 1 time
    185 (13.93%) aligned concordantly >1 times
    ----
    1123 pairs aligned concordantly 0 times; of these:
      51 (4.54%) aligned discordantly 1 time
    ----
    1072 pairs aligned 0 times concordantly or discordantly; of these:
      2144 mates make up the pairs; of these:
        3 (0.14%) aligned 0 times
        199 (9.28%) aligned exactly 1 time
        1942 (90.58%) aligned >1 times
99.89% overall alignment rate

# Para corregir el error con las muestras del grupo Obsesos2 se requiere eliminar los singletons o lecturas sin pareja, para lo cual se puede usar 
# diferentes paquetes como seqkit o bbmap en este caso se usaran ambos para distintos proporsitos.

# 4. Explorar la calidad de los archivos fastq.gz y ver algunas caracteristica usando el programa seqkit

$ for i in $(cat muestra.lista.txt); do seqkit stats --all Fastqs/$i*R1* Fastqs/$i*R2* >> Alineamiento/Estadisticas.Muestras.tsv; done

# Nota. El programa seqkit permite manipular y analizar los archivos FASTA y FASTQ para ver algunas caracteristicas de las lecturas o secuencias que estan
# en los archivos.

# sekqit stat, esta opcion del programa permite obtener un informe con las caracteristicas de las secuencias en el archivo, en este caso se pone atencion a
# la columna num_seq que indica el numero de lecturas por cada archivo fastq.gz en este caso

# --all, indica que nos presente toda la informacion de caracteristicas de los archivos

# Fastqs/$i*R1* Fastqs/$i*R2*, indican de donde tomar los archivos para el analisis correspondiente.

# >> Alineamiento/Estadisticas.Muestras.tsv, >> redirecciona la salida de la informacion a un directorio y se establece el nombre y extension del fichero que 
# guardara la informacion, el >> permite guardar cada linea sin la necesidad de borrar la anterior asi cada analisis queda registrado para su observacion.

# En este caso las muestras del grupo Obesos2 si tienen numeros distintos de lecturas entre sus archivos R1 y R2, por lo que se deben eliminar las lecturas 
# sin pareja


# 5. Para poder hacer la correcion sobre estos archivos se usara el programa repair.sh del paquete bbmaps

$ mkdir -p Alineamiento/Repaired # <- se crea el directorio para guardar las secuencias "reemparejadas"

$ nano muestras.repaired.txt # <- se guarda aqui unicamente  nombres de las muestras para la correcion: MargeSimpson, PattyBouvier, SelmaBouvier

$ $ for i in $(cat muestras.repaired.txt); do repair.sh -Xmx2g -in=Fastqs/$i"_R1.fastq.gz" -in2=Fastqs/$i"_R2.fastq.gz" -out=Alineamiento/Repaired/$i"_R1.repaired.fastq.gz" -out2=Alineamiento/Repaired/$i"_R2.repaired.fastq.gz" -outs=Alineamiento/Repaired/$i"singletons.fastq.gz"; done

# Nota. El programa repair.sh de bbmaps permite reemparejar las lecturas que coincidan entre los archivos R1 y R2 de una misma muestra, tambien permite guardar
# las lecturas sin pareja o singletons en un archivo aparte por si se requieren analizar luego.

# repair.sh, llama al programa

# -Xmx2g, esta opcion se uso para evitar que el programa se detenga y sirve para indicarle el uso maximo de RAM que puede usar en la Maquina Virtual en este 
# caso 2g de 4 disponibles.

# -in=Fastqs/$i"_R1.fastq.gz", indica la primera entrada de archivos fastq.gz que son los R1 de las muestras a reemparejar
# -in2=Fastqs/$i"_R2.fastq.gz", indica la segunda  entrada los correspondientes a archivos R2 de las muestras

# -out=Alineamiento/Repaired/$i"_R1.repaired.fastq.gz" , indica la salida del archivo R1 reemparejado
# -out2=Alineamiento/Repaired/$i"_R2.repaired.fastq.gz", indica la salida del archivo R2 reemparejado
# -outs=Alineamiento/Repaired/$i".repaired.fastq.gz", indica la salida de los singletons para guardarlos en caso de necesitarlos


# 6. Una vez se reemparejaron los archivos de las muestras con el problema, se ejecuta el alineamiento con Bowtie2. Cabe mencionar que otros programas que
# manejan pseudoalineamiento no requieren hacer este paso de reemparejar en caso de tener numeros distintos de lecturas.

$ for i in $(cat muestras.repaired.txt); do bowtie2 -x Alineamiento/Index/Referencia.index -1 Alineamiento/Repaired/$i*R1* -2 Alineamiento/Repaired/$i*R2* -p 4 -S Alineamiento/SAM/$i".sam"; done


# El informe corrobora que se generaron correctamente los alineamientos:


1264 reads; of these:
  1264 (100.00%) were paired; of these:
    653 (51.66%) aligned concordantly 0 times
    88 (6.96%) aligned concordantly exactly 1 time
    523 (41.38%) aligned concordantly >1 times
    ----
    653 pairs aligned concordantly 0 times; of these:
      82 (12.56%) aligned discordantly 1 time
    ----
    571 pairs aligned 0 times concordantly or discordantly; of these:
      1142 mates make up the pairs; of these:
        14 (1.23%) aligned 0 times
        10 (0.88%) aligned exactly 1 time
        1118 (97.90%) aligned >1 times
99.45% overall alignment rate
1264 reads; of these:
  1264 (100.00%) were paired; of these:
    712 (56.33%) aligned concordantly 0 times
    95 (7.52%) aligned concordantly exactly 1 time
    457 (36.16%) aligned concordantly >1 times
    ----
    712 pairs aligned concordantly 0 times; of these:
      82 (11.52%) aligned discordantly 1 time
    ----
    630 pairs aligned 0 times concordantly or discordantly; of these:
      1260 mates make up the pairs; of these:
        7 (0.56%) aligned 0 times
        4 (0.32%) aligned exactly 1 time
        1249 (99.13%) aligned >1 times
99.72% overall alignment rate
1256 reads; of these:
  1256 (100.00%) were paired; of these:
    698 (55.57%) aligned concordantly 0 times
    91 (7.25%) aligned concordantly exactly 1 time
    467 (37.18%) aligned concordantly >1 times
    ----
    698 pairs aligned concordantly 0 times; of these:
      79 (11.32%) aligned discordantly 1 time
    ----
    619 pairs aligned 0 times concordantly or discordantly; of these:
      1238 mates make up the pairs; of these:
        9 (0.73%) aligned 0 times
        8 (0.65%) aligned exactly 1 time
        1221 (98.63%) aligned >1 times
99.64% overall alignment rate
