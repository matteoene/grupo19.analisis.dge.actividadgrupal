"""
Script: control.calidad.py
Descripción: Paso de Control de calidad-Descripciòn del codigo.
Autor: Mateo Eliezer Correa Narvàez

"""

# <--- EXPLICACION DEL CODIGO PASO A PASO ---> #

# 1. Crear una carpeta para guardar los informes de control de calidad generados por el programa 

$ mkdir -p Quality/Raw Quality/MultiQc  Quality/Filtered # el comando mkdir -p permite crear un directorio/carpeta aun si la carpeta existe y evita conflictos

# 2. Crear un archivo .txt para enlistar las muestras y usar unicamente sus datos a lo largo del proceso

$ nano muestras.lista.txt # <- aqui se guardaron los nombres de los muestras a usarse, las que pertenecen al grupo obesos2 y normopeso

# Nota. En obesos2 estan: MargeSimpson, PattyBouvier, SelmaBOuvier. En normopeso: LisaSimpson, BartSimpson, MaggieSimpson. Se evito el uso de espacios para 
# conservar la presentacion en los archivos .fatq.gz.

# 3. Se carga el entorno de conda con los programas fastqc, multiqc

$ conda activate actividadgrupal 

# 4. Se realiza el analisis de control de calidad a los datos en formato .fastq.gz correspondiente a lo listado en muestras.lista.txt usando un bucle for.

$ for i in $(cat muestras.lista.txt); do fastqc Fastqs/$i*R1* Fastqs/$i*R2* -–outdir Quality/Raw -t 8, done

# Nota. En el comando; for inicia el bucle e i es la variable que guardarà los nombres que se extraen con $(cat muestra.lista.txt), do indica que
# programa ejecutar.

# Fastqs/$i*R1* indica donde estan los archivos de lecturas Forward (R1) de la muestra actual.
# Fastqs/$i*R2* indica donde estan los archivos de lectura Reverse (R2) de la muestra actual.

# --outdir indica el directorio donde se alojaran los resultados.

# 5. Como el programa fasqc entrega resultados individuales uno en formato .html y otro en formato fastqc.zip, se procede a unificarlos en un unico .html
# usando el programa multiqc.

$ multiqc Quality/Raw/ --title "Informe de control de calidad de secuencias: Obesos2 vs Normopeso" --comment "En el presente archivo se encuentran detallados los resultados del análisis de control de calidad a las secuencias sin filtrado ni limpieza previo. n\Las muestras corresponden a dos grupos: n\Obesos2: n\-Marge Simpson n\-SelmaBouvier n\-PattyBouvier n\Normopeso:  n\-Lisa Simpson n\-Bart Simpson n\-Maggie Simpson" -o Quality/Multiqc/ -n InformeMultiqc.html

# Nota. El comando multiqc recoge los archivos generados por programas como fastqc, para ello se especifica la ruta donde estan los archivos Quality/Raw
# --title "" ,permite especificar un texto como titulo inicial en el archivo .html recopilatorio
# --comment "",permite introducir un comentario u anotacion para ser presentado en el archivo recopilatorio
# -o Quality/Multiqc/, especifica la ruta de salida del informe 
# -n InformeMultiqc.html, especifica el nombre del archivo 



