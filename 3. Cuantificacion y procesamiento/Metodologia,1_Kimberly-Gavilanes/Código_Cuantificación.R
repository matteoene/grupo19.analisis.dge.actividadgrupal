"""
Script: cuantificacion_tximport.R
Descripción: Importación y cuantificación de la abundancia de transcritos de seis muestras mediante Salmon y tximport
Autor: Kimberly Naomi Gavilanes Armijos

"""
# <--- EXPLICACIÓN DEL CÓDIGO PASO A PASO ---> #

# 1. Instalar y cargar el paquete necesario (BiocManager y tximport)

> BiocManager::install("tximport", ask = FALSE, update = FALSE)
# Instala tximport desde Bioconductor, necesario para importar y resumir los resultados de Salmon.

> library(tximport)
# Carga tximport para trabajar con los archivos de cuantificación y obtener datos de expresión a nivel génico.

# 2. Identificar los archivos de cuantificación de Salmon

> archivos_quant <- c(
>   BartSimpson   = "quant.sf",
>   LisaSimpson   = "quant (1).sf",
>   MaggieSimpson = "quant (2).sf",
>   MargeSimpson  = "quant (3).sf",
>   PattyBouvier  = "quant (4).sf",
>   SelmaBouvier  = "quant (5).sf"
> )

# Se asignan los archivos quant.sf a cada una de las seis muestras, identificándolos con sus respectivos nombres.

# 3. Comprobar la existencia de los archivos

> print(file.exists(archivos_quant))

# Verifica que los seis archivos de cuantificación estén disponibles en el directorio de trabajo.

# 4. Importar la tabla de correspondencia transcrito-gen

> tx2gene <- read.csv("tx2gene.csv", stringsAsFactors = FALSE)

# Se carga la tabla que relaciona los identificadores de transcritos con sus respectivos genes, necesaria para resumir la expresión a nivel génico.

# 5. Importar y cuantificar la expresión génica con tximport

> txi <- tximport(
>   archivos_quant,
>   type = "salmon",
>   tx2gene = tx2gene,
>   ignoreTxVersion = FALSE,
>   countsFromAbundance = "lengthScaledTPM"
> )

# Se utiliza tximport para importar los resultados de Salmon y resumir la abundancia de transcritos a nivel de gen. 
# El parámetro lengthScaledTPM permite obtener estimaciones de conteo ajustadas por la longitud de los transcritos y basadas en TPM, 
# facilitando su utilización en análisis posteriores de expresión diferencial.


 
