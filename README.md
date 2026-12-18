# ARIEL
### Análisis de RNA-seq para IdEntificación de subtipos de Leucemia

> [English version](README.en.md)

Pipeline de Nextflow para la detección de fusiones génicas y variantes en muestras de RNA-seq de Leucemia Linfoblástica Aguda (LLA).

## Descripción

ARIEL integra múltiples herramientas para la detección y análisis de fusiones génicas:

| Herramienta | Función |
|-------------|---------|
| **STAR** | Alineamiento de lecturas contra genoma de referencia |
| **Arriba** | Detección de fusiones a partir de BAM |
| **RNApeg** | Generación de junctions para Cicero |
| **Cicero** | Detección de fusiones a partir de BAM y junctions |
| **FusionCatcher** | Detección de fusiones con base de datos propia |
| **RaScALL** | Detección de fusiones, SNVs, fusiones IGH, deleciones focales y DUX4 (especializado en LLA) |
| **Fungi** | Consenso de fusiones detectadas por los métodos anteriores |
| **Salmon** | Cuantificación de expresión génica |
| **ExprClusters** | Agrupamiento de muestras por expresión (CRLF2, DUX4) |
| **SubtypeClassifier** | Predicción del subtipo molecular de B-ALL por expresión (ensemble RF + XGBoost + Nearest Centroid + module score, entrenado con St. Jude) |
| **FusionSummary** | Reporte final con resultados integrados |

## Requisitos

- [Nextflow](https://www.nextflow.io/) >= 22.x
- [Docker](https://www.docker.com/)

## Instalación

### 1. Construir las imágenes de Docker

```bash
# Imagen principal: STAR, Salmon, Arriba, FusionCatcher, Fungi
bash docker/build_ariel.sh

# Imagen de RaScALL
bash docker/build_rascall.sh

# Imagen del clasificador de subtipos (R, ranger, xgboost, preprocessCore)
bash docker/build_classifier.sh
```

### 2. Preparar las referencias

`generaReferencias.sh` es el script maestro que ejecuta en orden los subscripts de `scripts/references/`. Cada subscript verifica si sus referencias ya están instaladas antes de descargar, por lo que es seguro reejecutar sin reinstalar lo que ya existe. Si un paso falla, se puede reejecutar solo ese subscript.

```bash
# Instalar todas las referencias
bash scripts/generaReferencias.sh /ruta/al/directorio/referencias

# O ejecutar un paso individual, por ejemplo:
bash scripts/references/03_star_index.sh /ruta/al/directorio/referencias
```

| Script | Contenido |
|--------|-----------|
| `01_cicero.sh` | Referencias de Cicero y RNApeg |
| `02_gencode.sh` | Anotaciones Gencode v42 (GTF y GFF3) |
| `03_star_index.sh` | Índice de STAR (requiere 01 y 02) |
| `04_fusioncatcher_db.sh` | Base de datos de FusionCatcher |
| `05_salmon_index.sh` | Índice de Salmon (desde transcriptoma Gencode v42) y tabla `geneId_transcriptId_geneName.tsv` |
| `08_civic_liftover.sh` | Tablas de variantes y evidencia clínica de CIViC, y cadena de liftOver hg38→hg19 de UCSC |
| `09_clasificador.sh` | Bundle del clasificador de subtipos. Se genera desde el caché de entrenamiento: `CLASSIFIER_CACHE=/ruta/a/data_to_run`. Sin él, el pipeline omite el clasificador |

Esto crea `GRCh38_no_alt/` con:

```
GRCh38_no_alt/
├── cicero_references/               # Referencias de Cicero y RNApeg
├── fusioncatcher_db/                # Base de datos de FusionCatcher
├── salmon_index/                    # Índice de Salmon
├── gencode.v42.annotation.gtf
├── gencode.v42.annotation.gff3
├── geneId_transcriptId_geneName.tsv # Tabla gene_id / transcript_id / gene_name
├── civic/                           # Tablas de CIViC (VariantSummaries, ClinicalEvidenceSummaries, VERSION)
├── liftover/                        # hg38ToHg19.over.chain.gz
├── clasificador/                    # Bundle del clasificador (bundle.rds, xgb_model.ubj, VERSION)
└── STAR_2.7.10b_index/              # Índice de STAR
```

### 3. Configurar los parámetros

```bash
bash scripts/generaParams.sh
```

El script solicita de forma interactiva las rutas y genera `config/params.yaml`. También se puede editar el archivo directamente.

### SampleSheet

Archivo TSV con las columnas `Sample`, `R1`, `R2`:

```
Sample	R1	R2
CA001	/ruta/CA001_R1.fastq.gz	/ruta/CA001_R2.fastq.gz
CA002	/ruta/CA002_R1.fastq.gz	/ruta/CA002_R2.fastq.gz
```

## Uso

```bash
bash run.sh
```

Cualquier argumento adicional se pasa directamente a Nextflow:

```bash
bash run.sh -resume
bash run.sh -resume -with-trace
```

## Parámetros

| Parámetro | Descripción | Default |
|-----------|-------------|---------|
| `resultsDir` | Directorio de resultados | — |
| `runSampleSheet` | Ruta del SampleSheet (TSV) | — |
| `referenceDir` | Directorio de referencias | — |
| `tpmPanel` | Tabla de TPMs de referencia (panel de genes) | — |
| `variantGenes` | Lista de genes para el reporte del panel de variantes, un símbolo por línea (archivo vacío = sin filtro por gen) | — |
| `workDir` | Directorio de trabajo de Nextflow | — |
| `method_counts` | Métodos mínimos que deben detectar una fusión | `10` |
| `supporting_reads` | Lecturas de soporte mínimas | `3` |
| `threadsSTAR` | Hilos para STAR | `4` |
| `threadsRascall` | Hilos para RaScALL | `4` |
| `classifierDir` | Bundle del clasificador de subtipos | `<referenceDir>/clasificador` |
| `classifierModuleNorm` | `reference`: cada muestra se clasifica sola; `batch`: z-score del module score entre las muestras de la corrida (script original) | `reference` |

## Estructura de resultados

```
resultsDir/
├── alignments/          # BAM y BAI (STAR)
├── junction/            # Junctions (RNApeg)
├── fusions/
│   ├── arriba/          # Fusiones detectadas por Arriba
│   ├── fusioncatcher/   # Fusiones detectadas por FusionCatcher
│   └── cicero/          # Fusiones detectadas por Cicero
├── fungi/               # Consenso de fusiones (Fungi)
├── rascall/             # Resultados de RaScALL
├── quantification/      # Cuantificación de expresión (Salmon)
├── ExprClusters/        # Resultados de clustering de expresión
├── clasificador/        # clasificacion_subtipos.csv (subtipo por expresión y probabilidades), comparacion_subtipos.csv (vs. subtipos del reporte de fusiones) y versión del modelo
└── reports/
    ├── hallazgos_principales.csv  # Fusiones principales, subtipos y breakpoints por muestra
    ├── hallazgos_otros.csv        # Fusiones secundarias, SNVs, deleciones focales, expresión CRLF2/DUX4
    └── variantes_panel.tsv        # Variantes de genes del panel de todas las muestras (incl. VUS / sin ClinVar), posición hg19 y CIViC
```

Las dos direcciones de una fusión (A--B y B--A) se reportan en una sola fila, con la orientación estándar si se detectó (p. ej. ETV6--RUNX1, BCR--ABL1, KMT2A--AFF1) o, si no, la de más métodos y lecturas. En la columna `Metodos` cada método lleva un código relativo a la fusión mostrada: **D** = detectó solo esa dirección, **R** = solo la recíproca, **A** = ambas (RaScALL va sin código). Punto de corte y lecturas corresponden a la dirección mostrada.

## Autores

- Alejandra Cervera
- Yun Hernández
- Erubiel Castillo

## Estructura del proyecto

```
ARIEL/
├── bin/
│   ├── preExprCluster.R                    # Genera matriz TPM desde cuantificaciones de Salmon
│   ├── kmeans.R                            # Clustering k-means por gen y generación de boxplots
│   ├── clasificaSubtipo.R                  # Clasificador de subtipos de B-ALL por expresión
│   ├── comparaSubtipos.R                   # Compara el subtipo del clasificador con el del reporte de fusiones
│   ├── generaReporteHallazgosPrincipales.R # Reporte de fusiones principales e integración con RaScALL
│   ├── generaReporteHallazgosOtros.R       # Reporte de fusiones secundarias, SNVs, deleciones y expresión
│   └── reporte_variantes_panel.R           # Reporte del panel de variantes con liftOver a hg19 y CIViC
├── config/
│   ├── nextflow.config                     # Configuración de infraestructura (Docker, workDir)
│   └── params.yaml                         # Parámetros del flujo de trabajo (rutas, hilos, umbrales)
├── docker/
│   ├── Dockerfile                          # Imagen principal (ariel-env)
│   ├── Rascall_Dockerfile                  # Imagen de RaScALL (rascall:1.0)
│   ├── Classifier_Dockerfile               # Imagen del clasificador (ariel-classifier:1.0)
│   ├── build_ariel.sh                      # Construye ariel-env
│   ├── build_rascall.sh                    # Construye rascall:1.0
│   └── build_classifier.sh                 # Construye ariel-classifier:1.0
├── modules/
│   └── modules.nf                          # Módulos del pipeline
├── scripts/
│   ├── generaParams.sh                     # Generador interactivo de config/params.yaml
│   ├── generaReferencias.sh                # Script maestro de referencias
│   ├── buildClassifierBundle.R             # Exporta el modelo entrenado a un bundle para clasificaSubtipo.R
│   └── references/                         # Subscripts por herramienta
│       ├── 01_cicero.sh
│       ├── 02_gencode.sh
│       ├── 03_star_index.sh
│       ├── 04_fusioncatcher_db.sh
│       └── 05_salmon_index.sh
├── main.nf                                 # Flujo de trabajo principal
└── run.sh                                  # Script de ejecucion del pipeline
```
