"""
Script: expresion.diferencial.limma.voom.R
Descripción: Importación de cuantificaciones de Salmon a nivel génico, análisis de expresión diferencial con limma-voom y generación de gráficos diagnósticos y exploratorios (PCA, Volcano y Heatmap) para el Grupo 19.
Autor: Kimberly Naomi Gavilanes Armijos

"""

# <--- EXPLICACION DEL CODIGO PASO A PASO ---> #

# 1. Instalar y cargar los paquetes necesarios (BiocManager, tximport, limma y edgeR)

> list.files(recursive = TRUE) # lista de forma recursiva los archivos disponibles en el directorio actual
> if (!requireNamespace("BiocManager", quietly = TRUE)) {
>   install.packages("BiocManager")
> } # verifica si BiocManager está instalado y, si no, lo instala desde CRAN
> BiocManager::install(c("tximport", "limma", "edgeR"), ask = FALSE, update = FALSE) # instala los paquetes de Bioconductor necesarios sin pedir confirmación interactiva
> library(tximport) # carga tximport para resumir abundancias de transcritos a nivel de gen
> library(limma) # carga limma para el modelado lineal y la prueba empírica de Bayes (eBayes)
> library(edgeR) # carga edgeR para crear el objeto DGEList, filtrar genes y calcular factores de normalización TMM

# Nota. Solo se requiere instalar los paquetes una vez; en ejecuciones posteriores basta con cargar las librerías (library(...)).

# 2. Establecer el directorio de trabajo y asociar los archivos quant.sf a cada muestra del Grupo 19

> setwd("C:/Users/User/Downloads/Grupo 19") # fija el directorio de trabajo donde se encuentran los archivos de cuantificación y tx2gene.csv

> archivos_quant <- c(
>   BartSimpson   = "quant.sf",
>   LisaSimpson   = "quant (1).sf",
>   MaggieSimpson = "quant (2).sf",
>   MargeSimpson  = "quant (3).sf",
>   PattyBouvier  = "quant (4).sf",
>   SelmaBouvier  = "quant (5).sf"
> ) # crea un vector con nombre que enlaza cada muestra con su archivo quant.sf correspondiente

> print(file.exists(archivos_quant)) # comprueba que los 6 archivos existan en la carpeta de trabajo (debe devolver 6 valores TRUE)

# Nota. En el Grupo 19, las muestras Normopeso son BartSimpson, LisaSimpson y MaggieSimpson, y las muestras Obeso2 son MargeSimpson, PattyBouvier y SelmaBouvier.
# Verifica siempre que cada archivo quant.sf esté asignado a la muestra correcta antes de continuar.

# 3. Cuantificación a nivel de gen con tximport
#Actividad grupal

> tx2gene <- read.csv("tx2gene.csv", stringsAsFactors = FALSE) # lee la tabla de correspondencia entre identificadores de transcrito y gen

> txi <- tximport(
>   archivos_quant,
>   type = "salmon",
>   tx2gene = tx2gene,
>   ignoreTxVersion = FALSE,
>   countsFromAbundance = "lengthScaledTPM"
> ) # importa los resultados de Salmon y agrupa los valores a nivel de gen usando lengthScaledTPM

# Nota. type = "salmon" indica el formato de entrada de cuantificación; tx2gene mapea cada transcrito a su gen;
# ignoreTxVersion = FALSE mantiene los identificadores de versión tal como figuran en tx2gene y los quant.sf;
# countsFromAbundance = "lengthScaledTPM" genera conteos escalados por longitud de transcrito y tamaño de librería.

