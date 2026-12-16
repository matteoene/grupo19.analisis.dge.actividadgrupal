
# ------------------------------------------ #
# Análisis de expresion diferencial - DESeq2 #
# ------------------------------------------ #

# <-- PRIMER APARTADO: PREPARACION DEL ENTORNO DE TRABAJO --> #

# 1. Instalación de paquetes para el análisis de expresión diferencial de los genes
# en nuestras muestras:

install.packages("BiocManager") # <- Paquete para el manejo de recursos del repositorio de BiocConductor y otros repositorios

BiocManager::install("tximport") # <- Permite importar los archivos generados con el paquete salmon en python para hacer la correspondiencia de conteo a gen
BiocManager::install("DESeq2", force = TRUE)  # <- Permite obtener datos de expresion diferencial de genes a partir de una matriz de conteo
BiocManager::install("EnhancedVolcano", force = TRUE) # <- Permite realizar gráficos tipo Volcanoplot para ver la sobreexpresion o subexpresion de genes
BiocManager::install("ComplexHeatmap") # <- permite hacer graficos de calor personalizados

install.packages("ggplot2") # <- Paquete la creacion de distintos tipos de plots
install.packages("tidyverse") # <- Ecosistema de multiples paquetes para la manipulacion, edicion y manejo de estructuras de datos como dataframes, matrices, listas, etc.

# Nota. La instalacion debe realizarse una unica vez en el programa y se debe repetir en caso 
# de usar otras versiones del lenguaje R para evitar incompatibilidad.

# 2. Carga de paquetes al entorno de Rstudio

library(tximport)
library(DESeq2)
library(EnhancedVolcano)
library(ggplot2)
library(tidyverse)
library(ComplexHeatmap)

# <--- SEGUNDO APARTADO: PREPARACIÓN DE DATOS ----> #

# 1. Indexamos los resultados de salmon dentro del entorno de Rstudio

# Se crea un vector para almacenar la direccion del directorio con los fichero de cuantificacion 
# que tienen los archivos quant.sf:
direccion <- "C:/Users/portatil/Desktop/MASTER EN BIOINFORMATICA/4. SECUENCIACIÓN Y ÓMICAS/2. Actividad 2 - Control de calidad de secuencias/ACTIVIDAD.GRUPAL/Cuantificacion"


# Se indexan todos los archivos de cuantificacion dentro de una lista:

archivos.qsf <- list.files(direccion, # <- direccion del directorio
                           pattern = "quant.sf$", # <- busca los archivos que termian en "quant.sf$"
                           recursive = TRUE, # <- permite buscar los archivos incluso dentro de otras carpetas
                           full.names = TRUE) # <- devuelve la direccion completa de cada archivo quant.sf por muestra 

# Se establecen los nombres de las muestras a cada ruta para su rastreo:

names(archivos.qsf) <- basename(dirname(archivos.qsf))

# Nota. names() permite asignar nombres o extraerlos de un objeto
# dirnames() extrae las rutas de cada directorio
# basenames() extrae el ultimo nombre de la ruta
# Ejemplo: 
# dirnames() -> "Cuantificacion/SelmaBouvier"
# basename() -> "SelmaBouvier"
# names() -> asigna los nombres a cada ruta

# 2. Importar el archivo .tsv para la correspondencia transcrito a gen y que se establezca
# dicho conteo de esa forma:

# Se extrae en un vector la ruta donde está alojado el archivo .tsv

direccion2 <- "C:/Users/portatil/Desktop/MASTER EN BIOINFORMATICA/4. SECUENCIACIÓN Y ÓMICAS/2. Actividad 2 - Control de calidad de secuencias/ACTIVIDAD.GRUPAL/Transcrito_a_Gen.tsv"

# Con la funcion .tsv se indexa el archivo al entorno de Rstudio

transcrito.gen <- read_tsv(direccion2, # <- direccion/ruta del archivo 
                           col_names = c("ID", "Gen")) # <- se incorporan nombres a cada columna/en 
                                                       # caso de ya contar con nombres para las columnas
                                                       # no hace falta

# 3. Unificar los archivos de conteo quant.sf$ con el archivo que tiene la correspondencia
# entre los transcritos a genes:

resultados <- tximport(archivos.qsf, # <- se especifican los diferentes archivos quant.sf
                             type = "salmon", # <- se indica que los datos proceden del programa salmon
                             tx2gene = transcrito.gen) # <- se indica donde esta la relacion transcrito a gen

# Nota. tximport() permite trabajar con distintos archivos de cuantificacion no solo
# con los que genera el programa salmon de Python, pero se requieren usar otro argumentos
# e incluso más parquetes.


class(resultados) # <- es una lista de cuatro matrices

# Importante. El objeto es una lista que guarda matrices con los diferentes resultados generados
# en el conteo con salmon: 
# - matriz de abundancia
# - matriz de conteo # <- nos interesa sacar esta matriz
# - matriz de extension por cada lectura


# Se indexa la matriz de conteo para trabajar con ella más tarde
matriz.conteo <- resultados$counts

# <---TERCER APARTADO: PREPARACIÓN DE METADATA ----> #

# 1. Indexar la tabla con el diseño experimental que contiene los datos de cada 
# muestra.

# Se indexa la ruta del archivo Design.csv con los metadatos del diseño experimental

direccion.metadatos<- "C:/Users/portatil/Desktop/MASTER EN BIOINFORMATICA/4. SECUENCIACIÓN Y ÓMICAS/2. Actividad 2 - Control de calidad de secuencias/ACTIVIDAD.GRUPAL/Design.csv"

diseño.exp <- read.csv(direccion.metadatos, # <- ruta con el archivo Design.csv
                       header = TRUE, # <- conserva los nombres de las columnas
                       stringsAsFactors = FALSE) # <- indica que los datos en cada columna no son factores (los asignaremos despues)

class(diseño.exp) # <- es un data frame

print(diseño.exp) # <- imprime el data frame dentro de la consola


# 2. Extraer las columna con información que nos interesa para la comparación de 
# los resultados del conteo

metadatos <- diseño.exp[, c("Sample", "Condition")] # <- extraen las columnas que coinciden con esos nombres

# 3. Cambiar uno de los niveles del factor Condition para evitar conflictos durante
# la ejecución de DESeq2:

metadatos$Condition[metadatos$Condition == 'Sobrepeso/Obeso2'] = 'Obeso2'

# Nota. metadatos$Condition selecciona la columna Condition dentro del data frame
# metadatos.
# [metadatos$Condition == 'Sobrepeso/Obeso2'], selecciona las filas que sean identicas a Sobrepeso/Obeso2
# = 'Obeso2' cambia los nombres de las filas a Obeso2

# 4. Filtrar las muestras para conservar unicamente las que son del grupo Obesos2 y
# Normopeso:

metadatos <- metadatos[match(colnames(matriz.conteo), metadatos$Sample),]

# Nota. match() permite hacer que coincidan dos elementos en funcion de algo en común
# colnames(matriz.conteo) <- extrae los nombres de las columnas de la matriz de conteo, en las columnas estan los nombres de las muestras
# metadatos$Sample <- extrae la columna de Sample con todas las muestras del diseño experimental
# [match(), ] <- hace coincidir las filas con los mismos nombres entre los dos objetos y elimina el resto

print(metadatos) # <- ahora se conservan los metadatos de las muestras que se analizaron


# 5. Comprobar que el orden de las muestras entra la matriz de conteo y los metadatos sea
# el mismo, es sumamente importante: 

identical(metadatos[,1], colnames(matriz.conteo)) # <- TRUE, son identicos

# Nota. la funcion identical evalua si coinciden dos elementos en funcion de una caracteristica
# devuelve un TRUE en caso de ser identicos o FALSE en caso de no serlo. 


# 6. Pasar la columna Sample a nombre de las filas del data frame metadatos

rownames(metadatos) <- metadatos$Sample


# 7. Eliminar la columna Sample, conservando las demás columnas para la comparacion/contrate

metadatos <- metadatos[,-1, drop = FALSE] # <- drop = FALSE evita que el data frame colapse al quedar con una sola columna


# 8. Establecer la columna Condition como factor

metadatos$Condition <- factor(metadatos$Condition, # <- selecciona la columna Condition 
                              levels = c("Normopeso", "Obeso2")) # <- transforma los nombres en las filas a niveles del factor

# <- SEXTO APARTADO: EXPLORACION DE LA MATRIZ DE CONTEO -> #

# 1. Identificar cuantos genes y muestras cuenta nuestra matriz

cat("Genes en la matriz:", nrow(matriz.conteo), "\n")

cat("Muestras en la matriz:", ncol(matriz.conteo),"\n Las muestras son:","\n", colnames(matriz.conteo))

# Entonces se registran 6 muestras en la matriz de conteo y 37 genes.

# 2. Identificar si existen genes con conteos iguales a 0

cat("Genes con 0 conteos en todas las muestras:", sum(rowSums(matriz.conteo) == 0), "\n")

# No existen genes con conteos iguales a 0 en las muestras #

# Nota. la funcion rowSums(matriz.conteo) ejecuta la suma los valores de cada fila (gen)
# presentes en la matriz y guarda cuantos hay por columna (muestra).

# sum(rowSums(matriz.conteo) == 0), evalua si existe alguna suma de un gen que sea igual a 0
# en ese caso devuelve un TRUE y permite saber en que muestras hay genes con conteo igual a 0

# Tambien se puede usar la siguiente funcion para saber cuantas filas (genes) tienen conteos 
# mayores a 0 por cada muestra:

colSums(matriz.conteo > 0)

# 3. Representar cuantos conteos totales hay por cada muestra

# Se crea un data frame con la conversion de numero de conteos a conteos por millon 

conteos.n <- data.frame(millones = colSums(matriz.conteo) / 1e6,
                        Condition = metadatos$Condition)

ggplot(conteos.n, aes(x = colnames(matriz.conteo), y = millones, fill = Condition)) +
  geom_col() +
  labs(y = "Conteos por Millón", 
       x = "Muestras", 
       title = "Conteos por cada muestra") +
  guides(fill = guide_legend(title = "Condicion")) + 
  ylim(0,0.003) +
  theme_classic() +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
        axis.text.x = element_text(angle = 90, hjust = 0.5),
        axis.title = element_text(face = "bold", hjust = 0.5, size = 10),
        legend.title = element_text(face = "bold", hjust = 0.5, size = 10))


# <- QUINTO APARTADO: ANALISIS DE EXPRESION DIFERENCIAL DE GENES -> #

# 1. Crear un objeto DESeqDataSet que unifique los datos de conteo y los metadatos 
# especificando la columna que se usará para el contraste:


deseq.data <- DESeqDataSetFromTximport(resultados, # <- se indica los archivos generados con tximport
                               colData=metadatos,  # <- el data frame con los metadatos
                               design=~Condition)  # <- el diseño sobre cual variable se hará el contraste

# Nota. Aqui se usa DESeqDataSetFromTximport en lugar de Matrix, esto porque los archivos generados
# para el conteo por el programa salmon son indexados por Tximport y contienen cuatro matrices.


# 2. Ejecutar DESeq2, en este caso no se filtrarán genes con conteos por debajo de cierto umbral
# debido a que están trabajandose pocos genes y filtrarlos no es tan necesario.

deseq.data <- DESeq(deseq.data)

# 3. Extraer los resultados del análisis diferencial seleccionando algunos parámetros

deseq.results <- results(deseq.data, # <- data set con todos los resultados
                         contrast=c("Condition", "Normopeso", "Obeso2"), 
                         alpha=0.05) # <- valor de significancia estadistica como umbral

# Nota. results() es la funcion del paquete DESeq2 para extraer los resultados del análisis hecho al ejecutar
# la funcion DESeq().

# contrast=c("Condition", "Normopeso", "Obeso2"), Define la variable para el contraste, Grupo de referencia, 
# Grupo sobre el que se compara, en ese orden.

# alpha = 0.05, es el valor de significancia estadístico para que un gen sea reconocido como diferencialmente 
# expresado (usando el valor de pajustado)

class(deseq.results) # <- el objeto es un DESeq2 por lo que para su manipulacion y
# uso se construirá un data frame

# 4. Contruir un data frame con la información del objeto results.deseq

df.deseq.results <- as.data.frame(deseq.results) # <- se transforma a data frame

df.deseq.results$Gene.Name <- rownames(df.deseq.results) # <- se añade una columna para pasar los genes a esta


# 5. Extraer los genes con valor de padj < 0.05 y el umbral de Log2FoldChange > 0.5

genes.dif.exp <- df.deseq.results[which(df.deseq.results$padj < 0.05 & abs(df.deseq.results$log2FoldChange) > 0.5), ]

# Nota. El argumento de [which(df.deseq.results$padj < 0.05 & abs(df.deseq.results$log2FoldChange) > 0.5), ],
# permite extraer los genes que cumplen dos condiciones: Uno que su valor padj < 0.05 y que Dos
# su log2FoldChange > 0.5, esto ultimo para filtrar mejor los genes con valores significativos.


genes_up   <- sum(genes.dif.exp$log2FoldChange > 0) # <- guarda los genes con log2FoldChange mayores a 0

genes_down <- sum(genes.dif.exp$log2FoldChange < 0) # <- guarda los genes con log2FoldChange menores a 0


# Imprimir en consola un resumen de los genes diferencialmente expresador, aquellos
# sobreexpresados e infraexpresados:
cat("DEGs totales:", nrow(genes.dif.exp), "| sobreexpresados:", genes_up, "| infraexpresados:", genes_down, "\n")


# <---- SEPTIMO APARTADO: VISUALIZACION ----> #

# 1. Construir un MA plot 

plotMA(deseq.results, # <- Recibe los datos de DESeq pero como data frame
       alpha = 0.05, # <- umbral de significancia estadistica para el p ajustado
       main = "MA-plot \nExpresion diferencial: Obeso2 vs Normopeso", # <- titulo del grafico
       colLine = "red", # <- color de la linea del eje Y
       colNonSig = "black") # <- color de los puntos no significativos

# 2. Contruir el volcano plot

# Eliminar los genes con valores NA dentro de la columna del valor p ajustado [padj]

volcano <- df.deseq.results[!is.na(df.deseq.results$padj), ] 

# Nota. !is.na() evalua si lo que está adentro tiene valores no disponibles o faltantes [NA], 
# si es distinto a NA lo conserva

# df.deseq.results$padj, indica que se evalue sobre la columna padj del data frame

# df.deseq.results[!is.na(df.deseq.results$padj), ], selecciona las filas del data frame 
# que cumplen con el criterio antes mencionado.

class(volcano) # <- el objeto es un data frame


# Se crea una columna para alojar la categoría de los genes, diferenciando
# cuales genes son signfiicativos y no significativos

volcano$Categoria <- "NS" # <- Se crea la columna y se llena con NS [No significativos]


# Dentro de la columna categoría se cambian los NS por su correspondiente categoria 
# para ello se valuan dos condiciones:

# Para genes sobreexpresados, que su p ajustado sea menor a 0.05 y que su log2FoldChange sea mayor a 0.5

volcano$Categoria[volcano$padj < 0.05 & volcano$log2FoldChange >  0.5] <- "Sobreexpresados"

# Para genes infraexpresados, que su p ajustado sea menor a 0.05 y que su log2FoldChange sea menor a -0.5

volcano$Categoria[volcano$padj < 0.05 & volcano$log2FoldChange < - 0.5] <- "Infraexpresados"


# Se crea el volcano plot usando ggplot2:

ggplot(volcano, aes(log2FoldChange, -log10(padj), colour = Categoria)) +
  geom_point(alpha = 1.0) +
  geom_text(aes(label = ifelse(Categoria != "NS", as.character(Gene.Name), "")),
            vjust = -0.8, 
            hjust = 0.5,
            size = 2.5,
            show.legend = FALSE) +
  scale_colour_manual(values = c(Sobreexpresados = "blue", 
                                 NS = "black", 
                                 Infraexpresados = "red")) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = 2) +
  geom_hline(yintercept = -log10(0.05), linetype = 2) +
  labs(title = "Volcano - Plot \nContraste: Obesos2 vs Normopeso",
       x = expression(paste(log[2],"FoldChange")),
       y = expression(paste("-",log[10],"(padj)"))) +
  coord_cartesian(ylim = c(0, 6)) +
  theme_classic() + theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
                          axis.title = element_text(hjust = 0.5, face = "bold", size = 10),
                          legend.title = element_text(hjust = 0.5, face = "bold", size = 10))

# 3. Construir el Heatmap para ver la expresion diferencial de los genes

# Establecer la semilla para reproducibilidad de resultados

set.seed(2002) # <- se escogió la semilla 2002
 
# Estabilizar la varianza de los datos mediante una transformación

vsd <- varianceStabilizingTransformation(deseq.data, blind = FALSE)

# Nota. Este paso es fundamental ya que permite reducir las 
# diferencias de variabilidad entre genes para no distorsionar 
# su representación en un plot.


# Extraer la matriz de conteos estandarizada

matriz.exp <- assay(vsd)[rownames(genes.dif.exp),,drop = FALSE]

# Nota. Aqui lo que se busca es extraer la matriz de expresion estandarizada con
# assay(vsd).
# El [rownames(genes.dif.exp),,drop = FALSE], permite conservar solamente las filas
# con los genes que son diferencialmente expresados y que se especificó arriba

View(matriz.exp)

# Escalar mediante Z-score para evitar sesgos en la comparacion

matriz.exp.escalado <- scale(matriz.exp)

# Nota. La matriz de expresion debe tener los genes en filas y las muestras en columnas
# en este caso ya lo tiene pero de ser necesario se debería transponer (invertir el orden fila-columna),

# El scale() permite normalizar los datos usando el cálculo del Z-score para facilitar la comparación de
# de los genes, de lo contrario genes con escalas mas altas de expresion podrían afectar el análisis

View(matriz.exp.escalado)


# Se crea una paleta de colores para los niveles del factor que estamos analizando: Condition.

color.anotaciones <- list(Condition = c("Obeso2" = "purple", 
                                        "Normopeso" =  "green"))

# Se crean las anotaciones para usarlas en el paquete ComplexHeatmap:

anotaciones <- HeatmapAnnotation(Condicion = metadatos$Condition, # <- Se especifican los niveles del factor
                                 col = color.anotaciones, # <- La paleta de colores
                                 simple_anno_size = unit(3.5, "mm"), # <- Modifica el tamaño de la barra en la parte supeior del Heatmap
                                 annotation_name_gp = gpar(fontsize = 10)) # <- Modifica el tamaño del texto de las anotaciones

# Se procede a construir el Heatmap

Heatplot <- Heatmap(matriz.exp.escalado, # <- La matriz con datos de expresion ya escalados
        name = "Z-score", # <- El tipo de normalizacion usada para que se indique en la leyenda
        col = circlize::colorRamp2(c(-3,0, 3), c("#2166AC", "white", "#B2182B")), # <- escala de colores para el mapa 
        cluster_rows = TRUE, # <- Se grafiquen los dendrogramas en las filas
        cluster_columns = TRUE, # <- Se grafiquen los dendrogramas en las columnas
        row_km = 2, # <- valor de k-means para la estimacion de grupos en los genes
        column_km = 2, # <- valor de k-means para la estimacion de grupos en las muestras
        top_annotation = anotaciones, # <- indica que anotaciones debe ir arriba
        column_title = "Heat Map - Contraste: Obesos2 vs Normopeso", # <- titulo del plot
        row_names_gp = grid::gpar(fontsize = 8), # <- tamaño de los nombres en las filas 
        row_dend_width = unit(15, "mm"), # <- tamaño del dendrograma en las filas
        column_names_gp = grid::gpar(fontsize = 8)) # <- tamaño de los nombres en las columnas 

# Se imprime el Heatmap:

Heatplot
