```r
"""
Script: expresion.diferencial.limma.voom.R
Descripción: Análisis de expresión diferencial entre los grupos Normopeso y Obeso2 mediante limma-voom. Incluye filtrado, normalización, análisis estadístico y generación de gráficos exploratorios (PCA, Volcano Plot y Heatmap).
Autor: Kimberly Naomi Gavilanes Armijos
"""

# <--- EXPLICACIÓN DEL CÓDIGO PASO A PASO ---> #

# 1. Instalar y cargar los paquetes necesarios

# Instalar BiocManager si no se encuentra disponible
> if (!requireNamespace("BiocManager", quietly = TRUE)) {
>   install.packages("BiocManager")
> }

# Instalar paquetes de Bioconductor
> BiocManager::install(
>   c("tximport", "limma", "edgeR"),
>   ask = FALSE,
>   update = FALSE
> )

# Instalar paquetes desde CRAN
> install.packages(c("pheatmap", "tidyr", "ggplot2", "ggrepel"))

# Cargar las librerías
> library(pheatmap)
> library(tximport)
> library(tidyr)
> library(limma)
> library(edgeR)
> library(ggplot2)
> library(ggrepel)

# Se instalan y cargan las herramientas necesarias para importar datos de expresión, realizar análisis estadísticos, normalizar las muestras y generar visualizaciones.

# 2. Definir las condiciones experimentales del Grupo 19

> grupo <- factor(
>   c("Normopeso", "Normopeso", "Normopeso",
>     "Obeso2", "Obeso2", "Obeso2"),
>   levels = c("Normopeso", "Obeso2")
> )

> diseno <- model.matrix(~ grupo)
> colnames(diseno) <- c("Intercept", "Obeso2_vs_Normopeso")

# Se establecen los grupos experimentales, considerando Normopeso como grupo de referencia y Obeso2 como grupo de comparación. Se genera una matriz de diseño que permite realizar el análisis estadístico entre ambas condiciones.

# 3. Filtrado y normalización de los datos

> dge <- DGEList(counts = txi$counts, group = grupo)

> keep <- filterByExpr(
>   dge,
>   design = diseno,
>   min.count = 1,
>   min.total.count = 2
> )

> dge <- dge[keep, , keep.lib.sizes = FALSE]
> dge <- normLibSizes(dge, method = "TMM")

# Se utiliza edgeR para organizar los datos de expresión en una matriz de conteos. Posteriormente, se eliminan los genes con baja expresión mediante filterByExpr y se aplica la normalización TMM, que corrige las diferencias en profundidad de secuenciación entre muestras.

# 4. Transformación voom y ajuste del modelo lineal

> v <- voom(dge, diseno, plot = TRUE)
> fit <- lmFit(v, diseno)
> fit <- eBayes(fit)

# Se aplica voom para transformar los datos de conteo en valores log2 y estimar la relación entre la media y la variabilidad de la expresión. Posteriormente, limma ajusta un modelo lineal y eBayes aplica la moderación empírica de varianza para evaluar las diferencias de expresión génica.

# 5. Obtener los resultados de expresión diferencial

> resultados <- topTable(
>   fit,
>   coef = "Obeso2_vs_Normopeso",
>   number = Inf,
>   adjust.method = "BH"
> )

> View(resultados)
> write.csv(
>   resultados,
>   "resultados_limma_voom_grupo19.csv",
>   row.names = TRUE
> )

# Se obtiene la tabla de expresión diferencial para la comparación Obeso2 frente a Normopeso. Se aplica el ajuste de Benjamini-Hochberg para controlar la tasa de falsos descubrimientos (FDR). Finalmente, los resultados se visualizan y exportan en formato CSV.

# 6. Visualizar la expresión de genes de interés

> genes_ver <- intersect(
>   c("LEP", "MC4R", "BDNF", "NTRK2", "FTO"),
>   rownames(v$E)
> )

> print(round(v$E[genes_ver, ], 2))

# Se seleccionan genes relacionados con el metabolismo y la obesidad para observar sus niveles de expresión normalizados en las seis muestras.

# 7. Análisis de componentes principales (PCA)

> pca <- prcomp(t(v$E), scale. = TRUE)

> plot(
>   pca$x[, 1], pca$x[, 2],
>   col = ifelse(grupo == "Normopeso", "steelblue", "firebrick"),
>   pch = 19,
>   cex = 1.8,
>   xlab = paste0("PC1 (", round(summary(pca)$importance[2, 1] * 100, 1), "%)"),
>   ylab = paste0("PC2 (", round(summary(pca)$importance[2, 2] * 100, 1), "%)"),
>   main = "PCA de muestras del Grupo 19"
> )

> text(pca$x[, 1], pca$x[, 2],
>      labels = colnames(v$E), pos = 3, cex = 0.85)

> legend("topright",
>        legend = c("Normopeso", "Obeso2"),
>        col = c("steelblue", "firebrick"),
>        pch = 19)

# Se realiza un análisis de componentes principales para explorar la distribución y similitud entre las muestras, identificando posibles agrupamientos según las condiciones experimentales.

# 8. Preparar los datos para el Volcano Plot

> df_volcano <- as.data.frame(resultados)
> df_volcano$gen <- rownames(df_volcano)
> df_volcano$neg_log10_adjp <- -log10(df_volcano$adj.P.Val)

> df_volcano$Categoria <- "NS"

# Se prepara la tabla de resultados y se calcula el -log10 del valor p ajustado. Se clasifican inicialmente todos los genes como no significativos (NS).

# Identificar genes sobreexpresados

> df_volcano$Categoria[
>   df_volcano$adj.P.Val < 0.05 &
>   df_volcano$logFC > 0.5
> ] <- "Sobreexpresado"

# Identificar genes infraexpresados

> df_volcano$Categoria[
>   df_volcano$adj.P.Val < 0.05 &
>   df_volcano$logFC < -0.5
> ] <- "Infraexpresado"

> df_volcano$Categoria

# Se clasifican los genes según su expresión diferencial. Se consideran sobreexpresados aquellos con logFC superior a 0.5 e infraexpresados aquellos con logFC inferior a -0.5, siempre que su valor p ajustado sea menor a 0.05.

# 9. Generar el Volcano Plot

> ggplot(df_volcano, aes(logFC, neg_log10_adjp, colour = Categoria)) +
>   geom_point(alpha = 1.0) +
>   geom_text_repel(
>     aes(label = ifelse(Categoria != "NS", as.character(gen), "")),
>     vjust = -0.8,
>     box.padding = 0.4,
>     point.padding = 0.3,
>     hjust = 0.5,
>     size = 4,
>     show.legend = FALSE
>   ) +
>   scale_colour_manual(
>     values = c(
>       Sobreexpresado = "red",
>       NS = "black",
>       Infraexpresado = "blue"
>     )
>   ) +
>   geom_vline(xintercept = c(-0.5, 0.5), linetype = 2) +
>   geom_hline(yintercept = -log10(0.05), linetype = 2) +
>   labs(
>     title = "Metodología 1 \nObesos2 vs Normopeso",
>     x = expression(paste(log[2], "FoldChange")),
>     y = expression(paste("-", log[10], "(padj)"))
>   ) +
>   coord_cartesian(ylim = c(0, 6)) +
>   theme_classic() +
>   theme(
>     plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
>     axis.title = element_text(hjust = 0.5, face = "bold", size = 14),
>     legend.title = element_text(hjust = 0.5, face = "bold", size = 14)
>   )

# Se genera el Volcano Plot para representar los genes diferencialmente expresados. El eje X muestra el cambio de expresión (logFC) y el eje Y representa la significancia estadística (-log10 del valor p ajustado). Los colores permiten distinguir genes sobreexpresados, infraexpresados y no significativos.

# 10. Seleccionar genes significativos para el Heatmap

> genes_hm <- rownames(
>   subset(resultados, adj.P.Val < 0.05)
> )

> mat_hm <- v$E[genes_hm, , drop = FALSE]

# Se seleccionan los genes con expresión diferencial significativa (adj.P.Val < 0.05) y se extraen sus valores de expresión normalizados para construir el mapa de calor.

# 11. Estandarizar los valores de expresión

> mat_z <- t(scale(t(mat_hm)))

# Se aplica una estandarización Z-score por gen, permitiendo comparar los patrones relativos de expresión entre las muestras.

# 12. Preparar las anotaciones de las muestras

> anot_col <- data.frame(
>   Condicion = grupo
> )

> rownames(anot_col) <- colnames(mat_z)

> anot_colores <- list(
>   Condicion = c(
>     "Normopeso" = "orange",
>     "Obeso2" = "purple"
>   )
> )

# Se construye una tabla de anotaciones que identifica la condición experimental de cada muestra. También se asignan colores para diferenciar visualmente ambos grupos.

# 13. Generar el Heatmap

> set.seed(1995)

> pheatmap::pheatmap(
>   mat_z,
>   main = "Metodología 1 \nObesos2 vs Normopeso",
>   color = colorRampPalette(
>     c("#4575B4", "#F7F7F7", "#D73027")
>   )(100),
>   breaks = seq(-2.5, 2.5, length.out = 101),
>   cluster_rows = TRUE,
>   cluster_cols = TRUE,
>   cutree_rows = 3,
>   cutree_cols = 2,
>   annotation_col = anot_col,
>   annotation_colors = anot_colores,
>   fontsize_row = 12,
>   fontsize_col = 12,
>   angle_col = 90,
>   border_color = NA
> )

# Se genera un mapa de calor para visualizar los patrones de expresión de los genes significativos. El agrupamiento jerárquico permite identificar similitudes entre genes y muestras, mientras que los colores representan los niveles relativos de expresión según el Z-score.
```
