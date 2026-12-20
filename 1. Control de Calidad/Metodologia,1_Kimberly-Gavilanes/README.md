### Control de calidad y filtrado de lecturas

Se utilizó **Trimmomatic** para realizar la limpieza y el filtrado de las lecturas de secuenciación (FASTQ), eliminando adaptadores, bases de baja calidad y lecturas demasiado cortas. Este procedimiento permitió obtener secuencias de mejor calidad para los análisis posteriores de alineamiento y cuantificación.

Sobre los archivos de lecturas pareadas (`*_R1.fastq.gz` y `*_R2.fastq.gz`), se creó el directorio `Trimmed/` y se ejecutó **Trimmomatic** en modo pareado (`PE`, `-threads 2`) mediante un bucle automatizado en Bash. Se aplicaron los siguientes parámetros de corte y filtrado:

| Parámetro | Corte aplicado | Justificación técnica |
| :--- | :--- | :--- |
| `LEADING:3` | Recorta bases al inicio (extremo 5') con calidad Phred < 3. | Elimina nucleótidos terminales con altísima probabilidad de error de secuenciación. |
| `TRAILING:3` | Recorta bases al final (extremo 3') con calidad Phred < 3. | Retira bases degradadas al final de la lectura donde la calidad óptica suele decaer. |
| `SLIDINGWINDOW:4:15` | Evalúa ventanas de 4 bases; corta cuando el promedio Phred < 15. | Elimina segmentos internos de baja calidad antes de que arrastren errores al mapeo. |
| `MINLEN:36` | Descarta cualquier lectura resultante con longitud < 36 pb. | Evita lecturas demasiado cortas que producen alineamientos ambiguos o múltiples. |
