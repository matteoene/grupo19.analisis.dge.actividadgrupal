"""
Script: Análisis de Enriquecimiento funcional - GESA y ORA
Descripción: Paso de Control de calidad-Descripciòn del codigo.
Autor: Mateo Eliezer Correa Narvàez

"""

# |-------------------------------------| #
#  Analisis de Enriquecimiento funcional  #
# |-------------------------------------| "


# <---- PRIMER APARTADO: PREPARACIÓN DEL ENTORNO ---->

# 1. Instalar los paquetes necesarios para el análisis de enriquecimiento

# Vector con los nombres de cada paquete:
pkgs_bioc <- c("clusterProfiler", "org.Hs.eg.db", "ReactomePA", "enrichplot")

# Función para instalar todos los paquetes en bucle:
for (p in pkgs_bioc) {
  if (!requireNamespace(p, quietly=TRUE)) BiocManager::install(p)
  library(p, character.only = TRUE)
}


# 2. Cargar los paquetes al entorno de trabajo durante la sesion:

library(clusterProfiler)
library(org.Hs.eg.db)
library(ReactomePA)
library(reactome.db)
library(enrichplot)


# <---- SEGUNDO APARTADO: MAPEO DE GENES ----> #

# 1. Crear un objeto que guarde la correspondencia de nuestros genes, con su 
# respectivo ENTREZID [identificador unico] que es usado por los paquetes para
# buscar en sus bases de datos:

mapeo.genes <- bitr(rownames(df.deseq.results),  # <- indicamos que tome los nombres de los genes de las filas
                    fromType = "SYMBOL",  # <- indicamos el tipo de nomenclatura, en este caso son nombres de genes asi que se coloca SYMBOL 
                    toType = "ENTREZID", 
                    OrgDb = org.Hs.eg.db)

# ---------------------------------------------------------------------------- #
# Nota. La funcion bitr() del paquete clusterProfiler permite convertir        #
# identificadores de genes entre distintos sistemas de nomenclatura.           #
#                                                                              #
# rownames(df.deseq.results), indicamos que tome los nombres de los genes de   #
#  las filas                                                                   #
#                                                                              #
# fromType = "SYMBOL", indicamos el tipo de nomenclatura, en este caso son     #
# nombres de genes asi que se coloca SYMBOL, en caso de ser otro tipo de       #
# nomenclatura se modifica el argumento                                        #
# toType = "ENTREZID", indica a que tipo de nomenclatura se cambia             #
# OrgDb = org.Hs.eg.db, indica en que base de datos se buscarán los ENTREZID   #
# ---------------------------------------------------------------------------- #

# |-- IMPORTANTE ----| #
# No todos los genes fueron correctamente mapeados, un 2,7 % no se encontró su 
# correspondencia en la base de datos. Por ende se buscará cuales fueron estos:

genes.no.mapeados <- setdiff(rownames(df.deseq.results),
                             mapeo.genes$SYMBOL)

# ---------------------------------------------------------------------------- #
# Nota. setdiff() permite identificar genes que están en un objeto pero no en  #
# el otro.                                                                     #
# ---------------------------------------------------------------------------- #

genes.no.mapeados # <- El gen que no se mapeo fue KIAA1109 que actualmente se llama
                  # BLTP1.

# 2. Sustituir el nombre antiguo del gen KIAA1109 por el nombre actual BLTP1

rownames(df.deseq.results)[rownames(df.deseq.results) == "KIAA1109"] <- "BLTP1"


# 3. ComprobaR que ahora se mapeen todos los genes:

mapeo.genes <- bitr(rownames(df.deseq.results),  # <- indicamos que tome los nombres de los genes de las filas
                    fromType = "SYMBOL",  # <- indicamos el tipo de nomenclatura, en este caso son nombres de genes asi que se coloca SYMBOL 
                    toType = "ENTREZID", 
                    OrgDb = org.Hs.eg.db)


# 4. Crear una lista de todos los genes y de los genes diferencialmente expresados 
# para ser usado en el análisis ORA:


# <- Total de genes mapeados -> #
universe_entrez <- unique(mapeo.genes$ENTREZID) # <- Son todos los genes con su ENTREZID


# <- Genes diferencialmente expresados -> #
deg_entrez      <- unique(mapeo.genes$ENTREZID[mapeo.genes$SYMBOL # <- Nombres de genes en el mapeo
                                               %in% rownames(genes.dif.exp)]) # <- Nombres de genes diferencialmente expresador

# ----------------------------------------------------------------------------- #
# Nota. La funcion unique() permite identificar que elementos están presentes   # 
# en un y otro objeto, devuelve esos elementos unicos.                          #
#                                                                               #
# [mapeo.genes$SYMBOL %in% rownames(genes.dif.exp)], lo que hace es buscar los  #
# nombres de los genes en la columna SYMBOL y compararlos con los de las filas  #
# en genes.dif.exp, si coinciden se guardan.                                    # 
# ------------------------------------------------------------------------------#


# 5. Comprobar cuantos genes están incluidos en cada objeto:

length(deg_entrez) # Son nuestros 8 genes diferencialmente expresados
length(universe_entrez) # Son 37 genes mapeados



# <---- TERCER APARTADO: ANÁLISIS DE ENRIQUECIMIENTO MEDIANTE ORA ----> #

# Un análisis ORA [Análisis de Sobrerepresentacion], es un método de enriquecimiento
# funcional que permite probar si los genes DEG [diferencialmente expresados] contienen
# más genes asociados que comparten una ruta o categoría biológica, de lo que se esperaria
# por cuestion de azar.

# 1. Ejecutar el análisis de enriquecimiento usando Gen Ontology

ego_bp <- enrichGO(gene = deg_entrez, universe = universe_entrez,
                   OrgDb = org.Hs.eg.db, keyType = "ENTREZID",
                   ont = "ALL",
                   pAdjustMethod = "BH",
                   pvalueCutoff = 1.0, qvalueCutoff = 1.0, # <- valores muy pemisivos por la baja cantidad de genes
                   minGSSize = 5, maxGSSize = 500,
                   readable = TRUE)


# 2. Transformar los resultados a un data frame para poder manipular los datos y
# columnas:

data.frame.ego <- as.data.frame(ego_bp)


# 3. Indicar cuantos terminos encontró el análisis de enriquecimiento funcional

nrow(data.frame.ego) # nº de términos 

# También se pueden ver los resultados por columnas y ver que categorían están
# resaltadas:

head(data.frame.ego[, c("ID", "Description", "GeneRatio", "Count", "p.adjust")])


# 3. Establecer las graficas para visualizacion de resultados

# Dot plot de Enriquecimiento funcional GO:

dotplot(ego_bp, showCategory = 4, split = "ONTOLOGY", label_format = 60) +
  ggtitle("ORA: enriquecimiento GO") + theme_classic() + labs( x = "Gene Ratio") +
  facet_grid(ONTOLOGY ~ ., scales = "free_y", space = "free_y") +
  theme(axis.text.y = element_text(size = 8, vjust = 0.5),
        plot.title = element_text(size = 12, hjust = 0.5, face = "bold"))

# 4. Transformar los nombres de genes de ENTREZID a SYMBOL:

ego_bp_symbol <- setReadable(ego_bp, 
                             OrgDb = org.Hs.eg.db,
                             keyType = "ENTREZID")

# 5. Gráfico de redes del análisis de enriquecimiento GO:

cnetplot(ego_bp_symbol, 
         showCategory = 6,
         color_category = "yellow",
         color_edge = "darkgray",
         color_item = "orange")

# 7. Realizar un ORA con Reactome para ver rutas metabólicas

e_reactome <- enrichPathway(gene = deg_entrez,
                            universe = universe_entrez,
                            organism = "human",
                            pvalueCutoff = 1.0,
                            pAdjustMethod = "BH",
                            minGSSize = 5,
                            qvalueCutoff = 1.0)

# 8. Transformar los resultados a un data frame para poder 
# manipular los resultados

df.e.reactome <- as.data.frame(e_reactome)


# 9. Ver el número de terminos asociados a la búsqueda:

nrow(df.e.reactome) # nº de términos


# 10. Mostrar los principales resultados e información importante dentro del 
# data frame

head(df.e.reactome[, c("ID", "Description", "GeneRatio", "Count", "p.adjust")]) # el primero es el principal


# 11. Realizar un diagrama de puntos

dotplot(e_reactome,showCategory = 10, title = "ORA - [Reactome]") + 
  theme_classic() + labs( x = "Gene Ratio") +
  theme(axis.text.y = element_text(size = 8, vjust = 0.5),
        plot.title = element_text(size = 12, hjust = 0.5, face = "bold"))


# 11. Realizar el diagrama de redes 

e_reactome_symbol <- setReadable(e_reactome, 
                                 OrgDb = org.Hs.eg.db, 
                                 keyType = "ENTREZID")

cnetplot(e_reactome_symbol, 
         showCategory = 6,
         color_category = "yellow",
         color_edge = "darkgray",
         color_item = "orange")




# <---- CUARTO APARTADO: ANÁLISIS DE ENRIQUECIMIENTO MEDIANTE GSEA ----> #

# Se seleccionó un análisis de enriquecimiento de conjunto de genes [GSEA] dado a que se 
# disponen de un numero reducido de genes y se desea hacer una exploración completa para
# ver patrones o rutas donde estén relacionados.

# Acotación: Aqui los genes se ordenarán por los valores de "stat" 
# (log2GC dividido por su error), que penaliza los genes con pocos conteos.


# 1. Crear una tabla combinada donde estén los valores de la columna stat:

mapeo.genes$Gene.ID <- mapeo.genes$SYMBOL # <- se crea una columna para que se pueda hacer la combinacion de tablas


gl <- merge(df.deseq.results[, c("Gene.ID", "stat")], mapeo.genes, by.x = "Gene.ID") # <- se unen las dos tablas por la columna Gene.Name


# 2. Realizar la limpieza y acomodar la tabla combinada:

gl <- gl[!is.na(gl$stat), ]  # <- Se eliminan filas con datos NA en la columna stat


# 3.Eliminar duplicados por ENTREZID (manteniendo el valor mayor de |log2FC|):

gl <- gl[!duplicated(gl$ENTREZID), ] 


# 4. Crear una lista de genes de forma descendente usando la funcion sort()

geneList <- sort(setNames(gl$stat, gl$ENTREZID), decreasing = TRUE)


# 5. Ejecutar el GSEA con la lista de genes, seleccionando la base de datos y el 
# termino de busqueda que es mediante los ENTREZID de los genes

gsea_go <- gseGO(geneList = geneList, # <- Lista de genes ordenados de acuerdo a su valor en stat
                 OrgDb = org.Hs.eg.db, # <- base de datos de anotaciones de humano [Homo sapiens] 
                 keyType = "ENTREZID", # <- Identificador para la base de datos
                 ont = "ALL",  # <- Tipo de ontología génica que se usará: BP (proceso biológico), MF (función molecular), CC (componente celular), ALL engloba todos
                 minGSSize = 2, # <- número mínimo de genes que debe tener un Grupo Ontologico [genes asociados a un mismo proceso] para ser consciderado 
                 maxGSSize = 50, # <- número maximo de genes que debe tener un GO [Grupo Ontológico]
                 pAdjustMethod = "BH", # <- Tipo de correcion para comparaciones multiples, BH corrige falsos positivos
                 pvalueCutoff = 1.0, # <- Umbral de p-valor que se usará para filtrar resultados
                 eps = 1e-10, # <- Valor minimo de precision para el p-valor, con 0 se da un cálculo más preciso
                 verbose = FALSE) # <- Evita mostrar mensajes durante la ejecución.


# 6. Mostrar los primeros 20 resultados indicando los valores por columnas:

head(gsea_go@result[, c("Description", "NES", "p.adjust")], 20) 


# 7. Elaboración de gráfico de puntos

dotplot(gsea_go, showCategory = 4, split = "ONTOLOGY", label_format = 60) +
  ggtitle("GSEA: enriquecimiento GO") + theme_classic() + labs( x = "Gene Ratio") +
  facet_grid(ONTOLOGY ~ ., scales = "free_y", space = "free_y") +
  theme(axis.text.y = element_text(size = 8, vjust = 0.5),
        plot.title = element_text(size = 12, hjust = 0.5, face = "bold"))


# 8. Realizar un análisis basado en busqueda de rutas metabólicas

gsea_reactome <- gsePathway(geneList = geneList,
                            organism = "human",
                            pvalueCutoff = 1.0,
                            pAdjustMethod = "BH",
                            minGSSize = 5,
                            maxGSSize = 500,
                            verbose = FALSE)

# 9. Transformar los resultados a un data frame para su manipulacion

gsea_reactome_df <- as.data.frame(gsea_reactome)


nrow(gsea_reactome_df) # <- número de rutas metabólicas encontradas en relacion a la lista de genes

gsea_reactome_df <- gsea_reactome_df[order(gsea_reactome_df$p.adjust),] # <- ordenar el data frame por su columna de valor de p.adjust 


# 10. Elaborar el gráfico de puntos

dotplot(gsea_reactome,showCategory = 10, title = "GSEA - [Reactome]") + 
  theme_classic() + labs( x = "Gene Ratio") +
  theme(plot.margin = margin(15, 15, 15, 15),
        axis.text.y = element_text(size = 8, vjust = 0.5),
        plot.title = element_text(size = 12, hjust = 0.5, face = "bold"))


# 11. Realizar el diagrama de redes 

gsea_reactome_symbol <- setReadable(gsea_reactome, 
                                 OrgDb = org.Hs.eg.db, 
                                 keyType = "ENTREZID")

cnetplot(gsea_reactome_symbol, 
         showCategory = 6,
         color_category = "yellow",
         color_edge = "darkgray",
         color_item = "orange")

