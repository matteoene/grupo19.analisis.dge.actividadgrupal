### Alineamiento de lecturas

### Metodología 1: Alineamiento y cuantificación con Salmon

Se utilizó **Salmon** para realizar el pseudoalineamiento de las lecturas y estimar la abundancia de transcritos, permitiendo obtener datos para el análisis de expresión génica.

### Metodología 2: Alineamiento con Bowtie2

Se empleó **Bowtie2** para alinear las lecturas de secuenciación contra una secuencia de referencia. Sin embargo,se tuvo que reeemparejar las librerias con las lecturas de cada muestra del grupo Obesos2, debido a diferencias en los archivos forward [R1] y reverse [R2], para lo cual se usó los programas bbmaps y seqkit. El resultado con las librerias ordenas, se obtuvo mediante samtools. 
