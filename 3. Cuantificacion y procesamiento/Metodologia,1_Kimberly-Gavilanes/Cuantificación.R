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

# 4. Definir los grupos experimentales y la matriz de diseño (Obeso2 frente a Normopeso)

> grupo <- factor(
>   c("Normopeso", "Normopeso", "Normopeso",
>     "Obeso2", "Obeso2", "Obeso2"),
>   levels = c("Normopeso", "Obeso2")
> ) # define el factor de condición fijando "Normopeso" como nivel de referencia y "Obeso2" como grupo de comparación

> diseno <- model.matrix(~ grupo) # construye la matriz de diseño experimental a partir del factor grupo
> colnames(diseno) <- c("Intercept", "Obeso2_vs_Normopeso") # asigna nombres claros a las columnas de la matriz de diseño

# 5. Filtrado por expresión, normalización TMM y transformación con voom

> dge <- DGEList(counts = txi$counts, group = grupo) # crea el objeto DGEList con la matriz de conteos a nivel de gen y los grupos
> keep <- filterByExpr(dge, design = diseno, min.count = 1, min.total.count = 2) # identifica los genes con expresión suficiente según el diseño
> dge <- dge[keep, , keep.lib.sizes = FALSE] # conserva únicamente los genes filtrados y recalcula los tamaños de librería
> dge <- normLibSizes(dge, method = "TMM") # calcula los factores de normalización TMM para compensar diferencias composicionales entre muestras

# 6. Ajuste del modelo lineal con limma-voom y exportación de resultados

> v <- voom(dge, diseno, plot = TRUE) # transforma los conteos a log2-CPM, estima la relación media-varianza y dibuja la curva de diagnóstico voom
> fit <- lmFit(v, diseno) # ajusta un modelo lineal ponderado por gen según la matriz de diseño
> fit <- eBayes(fit) # aplica moderación empírica de Bayes a los estadísticos t, varianzas y log-odds (B)

> resultados <- topTable(
>   fit,
>   coef = "Obeso2_vs_Normopeso",
>   number = Inf,
>   adjust.method = "BH"
> ) # extrae todos los genes ordenados para el contraste Obeso2_vs_Normopeso ajustando valores p por Benjamini-Hochberg (BH)

> View(resultados) # abre la tabla de resultados en el visor de RStudio
> write.csv(resultados, "resultados_limma_voom_grupo19.csv", row.names = TRUE) # exporta la tabla completa a un archivo CSV en el directorio de trabajo

# Nota. En la tabla resultados, logFC positivo indica mayor expresión en Obeso2 respecto a Normopeso y logFC negativo indica menor expresión en Obeso2;
# adj.P.Val corresponde al valor p ajustado por FDR (BH), tomándose habitualmente adj.P.Val < 0.05 como corte de significancia.

# 7. Revisión de expresión en escala voom y gráfico de componentes principales (PCA)

> genes_ver <- intersect(c("LEP", "MC4R", "BDNF", "NTRK2", "FTO"), rownames(v$E)) # selecciona los genes de interés que estén presentes en la matriz v$E
> print(round(v$E[genes_ver, ], 2)) # muestra los valores de expresión log2 normalizados (en escala voom) redondeados a 2 decimales por muestra

> pca <- prcomp(t(v$E), scale. = TRUE) # calcula el PCA transponiendo v$E para que las muestras sean filas y escalando variables
> plot(pca$x[, 1], pca$x[, 2],
>      col = ifelse(grupo == "Normopeso", "steelblue", "firebrick"),
>      pch = 19, cex = 1.8,
>      xlab = paste0("PC1 (", round(summary(pca)$importance[2, 1] * 100, 1), "%)"),
>      ylab = paste0("PC2 (", round(summary(pca)$importance[2, 2] * 100, 1), "%)"),
>      main = "PCA de muestras del Grupo 19") # grafica PC1 frente a PC2 coloreando cada muestra según su grupo y mostrando la varianza explicada
> text(pca$x[, 1], pca$x[, 2], labels = colnames(v$E), pos = 3, cex = 0.85) # añade el nombre de cada muestra sobre su punto en el PCA
> legend("topright", legend = c("Normopeso", "Obeso2"),
>        col = c("steelblue", "firebrick"), pch = 19) # agrega la leyenda de colores para Normopeso y Obeso2
