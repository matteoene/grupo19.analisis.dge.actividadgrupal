# Grupo19. Actividad grupal: Análisis de expresión diferencial de genes relacionados con la obesidad mediante RNA-seq 

**Repositorio del flujo de trabajo para la actividad grupal** 

El presente repositorio GitHub tiene como objetivo recopilar la información generada por el grupo para resolver la actividad grupal de la 
asignatura de Secuenciación y Ómicas de próxima generación. Para ello se realizó el análisis de la expresion diferencial de genes 
relacionados con la obesidad, los datos provienen de un conjunto de muestras simuladas de RNA-seq de seis personajes del universo de los 
Simpson, se hizo un contraste entre la condición Obsesos2 vs Normopeso.


## Estructura del repositorio

El repositorio se encuentra dividido en carpetas para cada uno de los pasos realizados en cumplimiento de la actividad, adicionalmente se subdividen en dos metodología una por cada integrante del grupo para el registro de resultados y el constaste posterior.

Cada carpeta de metodología cuenta con su propio README.md en el cual se guarda el código y explicacion generada por cada integrante para el seguimiento de su actividad. 

-> A continuación se muestra la estructura general del repositorio:

```
grupo19.analisis.dge.actividadgrupal/
├── 1. Control de Calidad/
│   ├── Metodologia,1_Kimberly-Gavilanes/
│   │   ├── README.txt
│   │   └── Trimmomatic/
│   │       ├── BartSimpson_R1_paired.fq.gz
│   │       ├── BartSimpson_R1_unpaired.fq.gz
│   │       ├── BartSimpson_R2_paired.fq.gz
│   │       ├── BartSimpson_R2_unpaired.fq.gz
│   │       ├── Controldecalidad.py
│   │       ├── LisaSimpson_R1_paired.fq.gz
│   │       ├── MaggieSimpson_R2_paired.fq.gz
│   │       ├── MaggieSimpson_R2_unpaired.fq.gz
│   │       ├── MargeSimpson_R1_paired.fq.gz
│   │       ├── MargeSimpson_R1_unpaired.fq.gz
│   │       ├── MargeSimpson_R2_paired.fq.gz
│   │       ├── README.md
│   │       ├── SelmaBouvier_R1_paired.fq.gz
│   │       ├── SelmaBouvier_R1_unpaired.fq.gz
│   │       ├── SelmaBouvier_R2_paired.fq.gz
│   │       └── SelmaBouvier_R2_unpaired.fq.gz
│   ├── Metodologia.2_Mateo-Correa/
│   │   ├── Código_control.de.calidad.py
│   │   ├── Informe.Control.de.Calidad.Multiple.html
│   │   ├── Multiqc/
│   │   │   ├── Informe.Control.de.Calidad.Multiple.html
│   │   │   └── InformeMultiqc_data/
│   │   │       ├── fastqc-status-check-heatmap.txt
│   │   │       ├── fastqc_adapter_content_plot.txt
│   │   │       ├── fastqc_overrepresented_sequences_plot.txt
│   │   │       ├── fastqc_per_base_n_content_plot.txt
│   │   │       ├── fastqc_per_base_sequence_quality_plot.txt
│   │   │       ├── fastqc_per_sequence_gc_content_plot_Counts.txt
│   │   │       ├── fastqc_per_sequence_gc_content_plot_Percentages.txt
│   │   │       ├── fastqc_per_sequence_quality_scores_plot.txt
│   │   │       ├── fastqc_sequence_counts_plot.txt
│   │   │       ├── fastqc_sequence_duplication_levels_plot.txt
│   │   │       ├── fastqc_top_overrepresented_sequences_table.txt
│   │   │       ├── llms-full.txt
│   │   │       ├── multiqc.log
│   │   │       ├── multiqc.parquet
│   │   │       ├── multiqc_citations.txt
│   │   │       ├── multiqc_data.json
│   │   │       ├── multiqc_fastqc.txt
│   │   │       ├── multiqc_general_stats.txt
│   │   │       ├── multiqc_software_versions.txt
│   │   │       └── multiqc_sources.txt
│   │   ├── README.txt
│   │   └── Raw/
│   │       ├── BartSimpson_R1_fastqc.html
│   │       ├── BartSimpson_R1_fastqc.zip
│   │       ├── BartSimpson_R2_fastqc.html
│   │       ├── BartSimpson_R2_fastqc.zip
│   │       ├── LisaSimpson_R1_fastqc.html
│   │       ├── LisaSimpson_R1_fastqc.zip
│   │       ├── LisaSimpson_R2_fastqc.html
│   │       ├── LisaSimpson_R2_fastqc.zip
│   │       ├── MaggieSimpson_R1_fastqc.html
│   │       ├── MaggieSimpson_R1_fastqc.zip
│   │       ├── MaggieSimpson_R2_fastqc.html
│   │       ├── MaggieSimpson_R2_fastqc.zip
│   │       ├── MargeSimpson_R1_fastqc.html
│   │       ├── MargeSimpson_R1_fastqc.zip
│   │       ├── MargeSimpson_R2_fastqc.html
│   │       ├── MargeSimpson_R2_fastqc.zip
│   │       ├── PattyBouvier_R1_fastqc.html
│   │       ├── PattyBouvier_R1_fastqc.zip
│   │       ├── PattyBouvier_R2_fastqc.html
│   │       ├── PattyBouvier_R2_fastqc.zip
│   │       ├── SelmaBouvier_R1_fastqc.html
│   │       ├── SelmaBouvier_R1_fastqc.zip
│   │       ├── SelmaBouvier_R2_fastqc.html
│   │       └── SelmaBouvier_R2_fastqc.zip
│   └── README.md
├── 2.  Alineamiento de Lecturas/
│   ├── Metodologia,1_Kimberly-Gavilanes/
│   │   ├── Alineamiento.py
│   │   ├── Index/
│   │   │   ├── duplicate_clusters.tsv
│   │   │   ├── index.ctab
│   │   │   ├── index.ectab
│   │   │   ├── index.refinfo
│   │   │   ├── index.ssi
│   │   │   ├── index.ssi.mphf
│   │   │   ├── info.json
│   │   │   ├── refseq.bin
│   │   │   ├── refseq_offsets.json
│   │   │   ├── transcriptoma_rna.fna
│   │   │   └── tx2gene.csv
│   │   └── Salmon/
│   │       ├── BartSimpsonquant.sf
│   │       ├── LisaSimpsonquant.sf
│   │       ├── MaggieSimpsonquant.sf
│   │       ├── MargeSimpsonquant.sf
│   │       ├── PattyBouvierquant.sf
│   │       └── SelmaBouvierquant.sf
│   ├── Metodologia.2_Mateo-Correa/
│   │   ├── Código_control.alineamiento.py
│   │   ├── Index/
│   │   │   ├── Referencia.index.1.bt2
│   │   │   ├── Referencia.index.2.bt2
│   │   │   ├── Referencia.index.3.bt2
│   │   │   ├── Referencia.index.4.bt2
│   │   │   ├── Referencia.index.rev.1.bt2
│   │   │   └── Referencia.index.rev.2.bt2
│   │   ├── README.txt
│   │   ├── Repaired/
│   │   │   ├── MargeSimpson_R1.repaired.fastq.gz
│   │   │   ├── MargeSimpson_R2.repaired.fastq.gz
│   │   │   ├── MargeSimpsonsingletons.fastq.gz
│   │   │   ├── PattyBouvier_R1.repaired.fastq.gz
│   │   │   ├── PattyBouvier_R2.repaired.fastq.gz
│   │   │   ├── PattyBouviersingletons.fastq.gz
│   │   │   ├── SelmaBouvier_R1.repaired.fastq.gz
│   │   │   ├── SelmaBouvier_R2.repaired.fastq.gz
│   │   │   └── SelmaBouviersingletons.fastq.gz
│   │   └── SAM/
│   │       ├── BartSimpson.sam
│   │       ├── LisaSimpson.sam
│   │       ├── MaggieSimpson.sam
│   │       ├── MargeSimpson.sam
│   │       ├── PattyBouvier.sam
│   │       └── SelmaBouvier.sam
│   └── README.md
├── 3. Cuantificacion y procesamiento/
│   ├── Metodologia,1_Kimberly-Gavilanes/
│   │   ├── BartSimpsonquant.sf
│   │   ├── Cuantificación.R
│   │   ├── LisaSimpsonquant.sf
│   │   ├── MaggieSimpsonquant.sf
│   │   ├── MargeSimpsonquant.sf
│   │   ├── PattyBouvierquant.sf
│   │   └── SelmaBouvierquant.sf
│   ├── Metodologia.2_Mateo-Correa/
│   │   ├── BAM/
│   │   │   ├── BartSimpson.bam
│   │   │   ├── LisaSimpson.bam
│   │   │   ├── MaggieSimpson.bam
│   │   │   ├── MargeSimpson.bam
│   │   │   ├── PattyBouvier.bam
│   │   │   └── SelmaBouvier.bam
│   │   ├── BartSimpson/
│   │   │   ├── aux_info/
│   │   │   │   ├── ambig_info.tsv
│   │   │   │   ├── expected_bias.gz
│   │   │   │   ├── fld.gz
│   │   │   │   ├── meta_info.json
│   │   │   │   ├── observed_bias.gz
│   │   │   │   └── observed_bias_3p.gz
│   │   │   ├── cmd_info.json
│   │   │   ├── libParams/
│   │   │   │   └── flenDist.txt
│   │   │   ├── lib_format_counts.json
│   │   │   ├── logs/
│   │   │   │   └── salmon_quant.log
│   │   │   └── quant.sf
│   │   ├── Código.cuantificacion.conteo.genes.py
│   │   ├── LisaSimpson/
│   │   │   ├── aux_info/
│   │   │   │   ├── ambig_info.tsv
│   │   │   │   ├── expected_bias.gz
│   │   │   │   ├── fld.gz
│   │   │   │   ├── meta_info.json
│   │   │   │   ├── observed_bias.gz
│   │   │   │   └── observed_bias_3p.gz
│   │   │   ├── cmd_info.json
│   │   │   ├── libParams/
│   │   │   │   └── flenDist.txt
│   │   │   ├── lib_format_counts.json
│   │   │   ├── logs/
│   │   │   │   └── salmon_quant.log
│   │   │   └── quant.sf
│   │   ├── MaggieSimpson/
│   │   │   ├── aux_info/
│   │   │   │   ├── ambig_info.tsv
│   │   │   │   ├── expected_bias.gz
│   │   │   │   ├── fld.gz
│   │   │   │   ├── meta_info.json
│   │   │   │   ├── observed_bias.gz
│   │   │   │   └── observed_bias_3p.gz
│   │   │   ├── cmd_info.json
│   │   │   ├── libParams/
│   │   │   │   └── flenDist.txt
│   │   │   ├── lib_format_counts.json
│   │   │   ├── logs/
│   │   │   │   └── salmon_quant.log
│   │   │   └── quant.sf
│   │   ├── MargeSimpson/
│   │   │   ├── aux_info/
│   │   │   │   ├── ambig_info.tsv
│   │   │   │   ├── expected_bias.gz
│   │   │   │   ├── fld.gz
│   │   │   │   ├── meta_info.json
│   │   │   │   ├── observed_bias.gz
│   │   │   │   └── observed_bias_3p.gz
│   │   │   ├── cmd_info.json
│   │   │   ├── libParams/
│   │   │   │   └── flenDist.txt
│   │   │   ├── lib_format_counts.json
│   │   │   ├── logs/
│   │   │   │   └── salmon_quant.log
│   │   │   └── quant.sf
│   │   ├── PattyBouvier/
│   │   │   ├── aux_info/
│   │   │   │   ├── ambig_info.tsv
│   │   │   │   ├── expected_bias.gz
│   │   │   │   ├── fld.gz
│   │   │   │   ├── meta_info.json
│   │   │   │   ├── observed_bias.gz
│   │   │   │   └── observed_bias_3p.gz
│   │   │   ├── cmd_info.json
│   │   │   ├── libParams/
│   │   │   │   └── flenDist.txt
│   │   │   ├── lib_format_counts.json
│   │   │   ├── logs/
│   │   │   │   └── salmon_quant.log
│   │   │   └── quant.sf
│   │   ├── README.txt
│   │   └── SelmaBouvier/
│   │       ├── aux_info/
│   │       │   ├── ambig_info.tsv
│   │       │   ├── expected_bias.gz
│   │       │   ├── fld.gz
│   │       │   ├── meta_info.json
│   │       │   ├── observed_bias.gz
│   │       │   └── observed_bias_3p.gz
│   │       ├── cmd_info.json
│   │       ├── libParams/
│   │       │   └── flenDist.txt
│   │       ├── lib_format_counts.json
│   │       ├── logs/
│   │       │   └── salmon_quant.log
│   │       └── quant.sf
│   └── README.md
├── 4. Análisis de expresion diferencial/
│   ├── Metodologia,1_Kimberly-Gavilanes/
│   │   ├── Código_análisis_expresión.R
│   │   ├── Plots/
│   │   │   ├── Heatmap.png
│   │   │   ├── PCA .png
│   │   │   ├── README.md
│   │   │   ├── Volcano Plot.png
│   │   │   └── voomMeanvariance.png
│   │   └── Tabla de resultados_ expresión diferencial__limma_voom.csv
│   ├── Metodologia.2_Mateo-Correa/
│   │   ├── Código_analisis.expresion-DESeq2-Plots.R
│   │   ├── Graficas.Plots-Análisis/
│   │   │   ├── Metodologia1.Heatmap.png
│   │   │   ├── Metodologia1.PCA.png
│   │   │   ├── MetodologiaConteo.Millon.plot.png
│   │   │   └── Metodología1.VolcanoPlot.png
│   │   └── README.txt
│   └── README.md
├── 5. Enriquecimiento funcional y metabolico/
│   ├── Metodologia.1_Kimberly-Gavilanes/
│   │   ├── GSEA-Plots/
│   │   │   ├── Metodologia1.GSEA.Red.Metabólica.png
│   │   │   ├── Metodología1.GSEA.GO.Dotplot.png
│   │   │   └── Metodología1.GSEA.Reactome.Dotplot.png
│   │   ├── ORA-Plots/
│   │   │   ├── Metodologia1.ORA.Red.Metabólica.png
│   │   │   ├── Metodología1.ORA.GO.Dotplot.png
│   │   │   ├── Metodología1.ORA.GO.Red.GO.png
│   │   │   └── Metodología1.ORA.Reactome.Dotplot.png
│   │   ├── codigo_analisis_Enriquecimiento.metodologia.1R.R
│   │   └── limma-voom.results.csv
│   ├── Metodologia.2_Mateo-Correa/
│   │   ├── GSEA-Plots/
│   │   │   ├── Metodologia2.GSEA.Red.Metabólica.png
│   │   │   ├── Metodología2.GSEA.GO.Dotplot.png
│   │   │   └── Metodología2.GSEA.Reactome.Dotplot.png
│   │   ├── ORA-Plots/
│   │   │   ├── Metodologia2.ORA.Red.Metabólica.png
│   │   │   ├── Metodología2.ORA.GO.Dotplot.png
│   │   │   ├── Metodología2.ORA.GO.Red.GO.png
│   │   │   └── Metodología2.ORA.Reactome.Dotplot.png
│   │   ├── codigo_analisis_Enriquecimiento.metodologia.2.R
│   │   ├── deseq.results.csv
│   │   └── matriz.expresion.diferencial.csv
│   └── README.md
├── 6. Bibliografia/
│   └── Bibliografía.txt
├── LICENSE
└── README.md

```


