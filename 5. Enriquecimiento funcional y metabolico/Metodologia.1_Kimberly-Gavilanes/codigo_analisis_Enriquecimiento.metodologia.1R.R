
"""
Script: Análisis de Enriquecimiento funcional - GESA y ORA
Descripción: Paso de Control de calidad-Descripciòn del codigo.
Autor: Mateo Eliezer Correa Narváez

"""

# |-------------------------------------| #
#  Analisis de Enriquecimiento funcional  #
# |-------------------------------------| "


# 1. Importar el dataset con los resultados de limma-voom

direccion3 <- "C:/Users/portatil/Desktop/MASTER EN BIOINFORMATICA/4. SECUENCIACIÓN Y ÓMICAS/2. Actividad 2 - Control de calidad de secuencias/ACTIVIDAD.GRUPAL/Enriquecimiento/limma-voom.results.csv"

limma.voom <- read.csv(direccion3)

limma.voom$Gene.ID <- limma.voom$X

# 2. Mapear los genes

mapeo.genes2 <- bitr(limma.voom$X,  # <- indicamos que tome los nombres de los genes de la columna X
                    fromType = "SYMBOL",  # <- indicamos el tipo de nomenclatura, en este caso son nombres de genes asi que se coloca SYMBOL 
                    toType = "ENTREZID", 
                    OrgDb = org.Hs.eg.db)

genes.no.mapeados2 <- setdiff(limma.voom$X,
                             mapeo.genes2$SYMBOL)

genes.no.mapeados2 # <- El gen que no se mapeo fue KIAA1109 que actualmente se llama
                   # BLTP1.

# 2. Sustituir el nombre antiguo del gen KIAA1109 por el nombre actual BLTP1

limma.voom$X[limma.voom$X == "KIAA1109"] <- "BLTP1"

# 3. ComprobaR que ahora se mapeen todos los genes:

mapeo.genes2 <- bitr(limma.voom$X,  # <- indicamos que tome los nombres de los genes de la columna X
                     fromType = "SYMBOL",  # <- indicamos el tipo de nomenclatura, en este caso son nombres de genes asi que se coloca SYMBOL 
                     toType = "ENTREZID", 
                     OrgDb = org.Hs.eg.db)

# 4. Crear una lista de todos los genes y de los genes diferencialmente expresados 
# para ser usado en el análisis ORA:


# <- Total de genes mapeados -> #
universe_entrez2 <- unique(mapeo.genes2$ENTREZID) # <- Son todos los genes con su ENTREZID


# <- Genes diferencialmente expresados -> #

genes.dif.limma.voom <- c("UHMK1","BDNF", "LEP", "CADM2", "NTRK2", "MC4R", 
                          "UBR2", "SIM1")

deg_entrez2 <- unique(mapeo.genes2$ENTREZID[mapeo.genes2$SYMBOL # <- Nombres de genes en el mapeo
                                               %in% genes.dif.limma.voom]) # <- Nombres de genes diferencialmente expresador


length(universe_entrez2)
length(deg_entrez2)


# <---- TERCER APARTADO: ANÁLISIS DE ENRIQUECIMIENTO MEDIANTE ORA ----> #

# 1. Ejecutar el análisis de enriquecimiento usando Gen Ontology

ego_bp2 <- enrichGO(gene = deg_entrez2, universe = universe_entrez2,
                   OrgDb = org.Hs.eg.db, keyType = "ENTREZID",
                   ont = "ALL",
                   pAdjustMethod = "BH",
                   pvalueCutoff = 1.0, qvalueCutoff = 1.0, # <- valores muy pemisivos por la baja cantidad de genes
                   minGSSize = 5, maxGSSize = 500,
                   readable = TRUE)

# 2. Transformar los resultados a un data frame para poder manipular los datos y
# columnas:

data.frame.ego2 <- as.data.frame(ego_bp2)


# 3. Indicar cuantos terminos encontró el análisis de enriquecimiento funcional

nrow(data.frame.ego2) # nº de términos 

# También se pueden ver los resultados por columnas y ver que categorían están
# resaltadas:

head(data.frame.ego2[, c("ID", "Description", "GeneRatio", "Count", "p.adjust")])


# 3. Establecer las graficas para visualizacion de resultados

# Dot plot de Enriquecimiento funcional GO:

dotplot(ego_bp2, showCategory = 4, split = "ONTOLOGY", label_format = 60) +
  ggtitle("ORA: enriquecimiento GO") + theme_classic() + labs( x = "Gene Ratio") +
  facet_grid(ONTOLOGY ~ ., scales = "free_y", space = "free_y") +
  theme(axis.text.y = element_text(size = 8, vjust = 0.5),
        plot.title = element_text(size = 12, hjust = 0.5, face = "bold"))


# 4. Transformar los nombres de genes de ENTREZID a SYMBOL:

ego_bp_symbol2 <- setReadable(ego_bp2, 
                             OrgDb = org.Hs.eg.db,
                             keyType = "ENTREZID")

# 5. Gráfico de redes del análisis de enriquecimiento GO:

cnetplot(ego_bp_symbol2, 
         showCategory = 6,
         color_category = "yellow",
         color_edge = "darkgray",
         color_item = "orange")


# 7. Realizar un ORA con Reactome para ver rutas metabólicas

e_reactome2 <- enrichPathway(gene = deg_entrez2,
                            universe = universe_entrez2,
                            organism = "human",
                            pvalueCutoff = 1.0,
                            pAdjustMethod = "BH",
                            minGSSize = 5,
                            qvalueCutoff = 1.0)

# 8. Transformar los resultados a un data frame para poder 
# manipular los resultados

df.e.reactome2 <- as.data.frame(e_reactome2)


# 9. Ver el número de terminos asociados a la búsqueda:

nrow(df.e.reactome2) # nº de términos


# 10. Mostrar los principales resultados e información importante dentro del 
# data frame

head(df.e.reactome2[, c("ID", "Description", "GeneRatio", "Count", "p.adjust")]) # el primero es el principal


# 11. Realizar el dotplot

# 11. Realizar un diagrama de puntos

dotplot(e_reactome2,showCategory = 10, title = "ORA - [Reactome]") + 
  theme_classic() + labs( x = "Gene Ratio") +
  theme(axis.text.y = element_text(size = 8, vjust = 0.5),
        plot.title = element_text(size = 12, hjust = 0.5, face = "bold"))

# 12. Realizar el diagrama de redes 

e_reactome_symbol2 <- setReadable(e_reactome2, 
                                 OrgDb = org.Hs.eg.db, 
                                 keyType = "ENTREZID")

cnetplot(e_reactome_symbol2, 
         showCategory = 6,
         color_category = "yellow",
         color_edge = "darkgray",
         color_item = "orange")


# <---- CUARTO APARTADO: ANÁLISIS DE ENRIQUECIMIENTO MEDIANTE GSEA ----> #

# 1. Crear una tabla combinada donde estén los valores de la columna stat:

mapeo.genes2$Gene.ID <- mapeo.genes2$SYMBOL # <- se crea una columna para que se pueda hacer la combinacion de tablas


gl2 <- merge(limma.voom[, c("Gene.ID", "t")], mapeo.genes2, by.x = "Gene.ID") # <- se unen las dos tablas por la columna Gene.Name


# 2. Realizar la limpieza y acomodar la tabla combinada:

gl2 <- gl[!is.na(gl$t), ]  # <- Se eliminan filas con datos NA en la columna stat


# 3.Eliminar duplicados por ENTREZID (manteniendo el valor mayor de |log2FC|):

gl2 <- gl[!duplicated(gl$ENTREZID), ] 


# 4. Crear una lista de genes de forma descendente usando la funcion sort()

geneList2 <- sort(setNames(gl$t, gl$ENTREZID), decreasing = TRUE)


# 5. Ejecutar el GSEA con la lista de genes, seleccionando la base de datos y el 
# termino de busqueda que es mediante los ENTREZID de los genes

gsea_go2 <- gseGO(geneList = geneList2, # <- Lista de genes ordenados de acuerdo a su valor en stat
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

head(gsea_go2@result[, c("Description", "NES", "p.adjust")], 20) 


# 7. Elaboración de gráfico de puntos

dotplot(gsea_go2, showCategory = 4, split = "ONTOLOGY", label_format = 60) +
  ggtitle("GSEA: enriquecimiento GO") + theme_classic() + labs( x = "Gene Ratio") +
  facet_grid(ONTOLOGY ~ ., scales = "free_y", space = "free_y") +
  theme(axis.text.y = element_text(size = 8, vjust = 0.5),
        plot.title = element_text(size = 12, hjust = 0.5, face = "bold"))


# 8. Realizar un análisis basado en busqueda de rutas metabólicas

gsea_reactome2 <- gsePathway(geneList = geneList2,
                            organism = "human",
                            pvalueCutoff = 1.0,
                            pAdjustMethod = "BH",
                            minGSSize = 5,
                            maxGSSize = 500,
                            verbose = FALSE)

# 9. Transformar los resultados a un data frame para su manipulacion

gsea_reactome_df2 <- as.data.frame(gsea_reactome2)


nrow(gsea_reactome_df2) # <- número de rutas metabólicas encontradas en relacion a la lista de genes

gsea_reactome_df2 <- gsea_reactome_df2[order(gsea_reactome_df2$p.adjust),] # <- ordenar el data frame por su columna de valor de p.adjust 


# 10. Elaborar el gráfico de puntos

dotplot(gsea_reactome2,showCategory = 10, title = "GSEA - [Reactome]") + 
  theme_classic() + labs( x = "Gene Ratio") +
  theme(plot.margin = margin(15, 15, 15, 15),
        axis.text.y = element_text(size = 8, vjust = 0.5),
        plot.title = element_text(size = 12, hjust = 0.5, face = "bold"))


# 11. Realizar el diagrama de redes 

gsea_reactome_symbol2 <- setReadable(gsea_reactome2, 
                                    OrgDb = org.Hs.eg.db, 
                                    keyType = "ENTREZID")

cnetplot(gsea_reactome_symbol2, 
         showCategory = 6,
         color_category = "yellow",
         color_edge = "darkgray",
         color_item = "orange")
