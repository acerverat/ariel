# ARIEL
### Artificial intelligence Rnaseq IdEntification of Leukemia subtypes

> [Versión en español](README.md)

Nextflow pipeline for gene fusion detection and variant analysis in RNA-seq samples from Acute Lymphoblastic Leukemia (ALL).

## Description

ARIEL integrates multiple bioinformatics tools for the detection and analysis of gene fusions:

| Tool | Function |
|------|----------|
| **STAR** | Read alignment against a reference genome |
| **Arriba** | Fusion detection from BAM files |
| **RNApeg** | Splice junction generation for Cicero |
| **Cicero** | Fusion detection from BAM and junctions |
| **FusionCatcher** | Fusion detection using its own database |
| **RaScALL** | Detection of fusions, SNVs, IGH fusions, focal deletions, and DUX4 (ALL-specialized) |
| **Fungi** | Consensus of fusions detected by the methods above |
| **Salmon** | Gene expression quantification |
| **ExprClusters** | Sample clustering by expression (CRLF2, DUX4) |
| **SubtypeClassifier** | Expression-based B-ALL molecular subtype prediction (RF + XGBoost + Nearest Centroid + module score ensemble, trained on St. Jude) |
| **FusionSummary** | Final integrated results report |

## Requirements

- [Nextflow](https://www.nextflow.io/) >= 22.x
- [Docker](https://www.docker.com/)

## Installation

### 1. Build the Docker images

```bash
# Main image: STAR, Salmon, Arriba, FusionCatcher, Fungi
bash docker/build_ariel.sh

# RaScALL image
bash docker/build_rascall.sh

# Subtype classifier image (R, ranger, xgboost, preprocessCore)
bash docker/build_classifier.sh
```

### 2. Prepare reference files

`generaReferencias.sh` is the master script that runs the subscripts in `scripts/references/` in order. Each subscript checks whether its references are already installed before downloading, so it is safe to rerun without reinstalling existing data. If a step fails, only that subscript needs to be rerun.

```bash
# Install all references
bash scripts/generaReferencias.sh /path/to/references

# Or run a single step, for example:
bash scripts/references/03_star_index.sh /path/to/references
```

| Script | Content |
|--------|---------|
| `01_cicero.sh` | Cicero and RNApeg references |
| `02_gencode.sh` | Gencode v42 annotations (GTF and GFF3) |
| `03_star_index.sh` | STAR index (requires 01 and 02) |
| `04_fusioncatcher_db.sh` | FusionCatcher database |
| `05_salmon_index.sh` | Salmon index (built from Gencode v42 transcriptome) and `geneId_transcriptId_geneName.tsv` table |
| `08_civic_liftover.sh` | CIViC variant and clinical evidence tables, and UCSC hg38→hg19 liftOver chain |
| `09_clasificador.sh` | Subtype classifier bundle. Built from the training cache: `CLASSIFIER_CACHE=/path/to/data_to_run`. Without it, the pipeline skips the classifier |

This creates `GRCh38_no_alt/` with:

```
GRCh38_no_alt/
├── cicero_references/               # Cicero and RNApeg references
├── fusioncatcher_db/                # FusionCatcher database
├── salmon_index/                    # Salmon index
├── gencode.v42.annotation.gtf
├── gencode.v42.annotation.gff3
├── geneId_transcriptId_geneName.tsv # gene_id / transcript_id / gene_name table
├── civic/                           # CIViC tables (VariantSummaries, ClinicalEvidenceSummaries, VERSION)
├── liftover/                        # hg38ToHg19.over.chain.gz
├── clasificador/                    # Classifier bundle (bundle.rds, xgb_model.ubj, VERSION)
└── STAR_2.7.10b_index/              # STAR index
```

### 3. Configure parameters

```bash
bash scripts/generaParams.sh
```

The script interactively prompts for paths and generates `config/params.yaml`. The file can also be edited directly.

### SampleSheet

A TSV file with columns `Sample`, `R1`, `R2`:

```
Sample	R1	R2
CA001	/path/to/CA001_R1.fastq.gz	/path/to/CA001_R2.fastq.gz
CA002	/path/to/CA002_R1.fastq.gz	/path/to/CA002_R2.fastq.gz
```

## Usage

```bash
bash run.sh
```

Any additional arguments are passed directly to Nextflow:

```bash
bash run.sh -resume
bash run.sh -resume -with-trace
```

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `resultsDir` | Output directory | — |
| `runSampleSheet` | Path to the SampleSheet (TSV) | — |
| `referenceDir` | References directory | — |
| `tpmPanel` | Reference TPM table (gene panel) | — |
| `variantGenes` | Gene list for the variant panel report, one symbol per line (empty file = no gene filter) | — |
| `workDir` | Nextflow work directory | — |
| `method_counts` | Minimum number of methods required to call a fusion | `10` |
| `supporting_reads` | Minimum supporting reads for a fusion | `3` |
| `threadsSTAR` | Threads for STAR | `4` |
| `threadsRascall` | Threads for RaScALL | `4` |
| `classifierDir` | Subtype classifier bundle | `<referenceDir>/clasificador` |
| `classifierModuleNorm` | `reference`: each sample is classified on its own; `batch`: module score z-scored across the run's samples (original script) | `reference` |

## Output structure

```
resultsDir/
├── alignments/          # BAM and BAI files (STAR)
├── junction/            # Junction files (RNApeg)
├── fusions/
│   ├── arriba/          # Fusions detected by Arriba
│   ├── fusioncatcher/   # Fusions detected by FusionCatcher
│   └── cicero/          # Fusions detected by Cicero
├── fungi/               # Fusion consensus (Fungi)
├── rascall/             # RaScALL results
├── quantification/      # Expression quantification (Salmon)
├── ExprClusters/        # Expression clustering results
├── clasificador/        # clasificacion_subtipos.csv (expression subtype and probabilities), comparacion_subtipos.csv (vs. fusion report subtypes) and model version
└── reports/
    ├── hallazgos_principales.csv  # Main fusions, subtypes, and breakpoints per sample
    ├── hallazgos_otros.csv        # Secondary fusions, SNVs, focal deletions, CRLF2/DUX4 expression
    └── variantes_panel.tsv        # Panel gene variants for all samples (incl. VUS / not in ClinVar), hg19 position and CIViC
```

Both directions of a fusion (A--B and B--A) are reported in one row, using the standard orientation when it was detected (e.g. ETV6--RUNX1, BCR--ABL1, KMT2A--AFF1) or otherwise the one with most methods and reads. In the `Metodos` column each method carries a code relative to the fusion shown: **D** = detected only that direction, **R** = only the reciprocal, **A** = both (RaScALL has no code). Breakpoint and reads refer to the direction shown.

## Authors

- Alejandra Cervera
- Yun Hernández
- Erubiel Castillo

## Project structure

```
ARIEL/
├── bin/
│   ├── preExprCluster.R                    # Builds TPM matrix from Salmon quantifications
│   ├── kmeans.R                            # k-means clustering per gene and boxplot generation
│   ├── clasificaSubtipo.R                  # Expression-based B-ALL subtype classifier
│   ├── comparaSubtipos.R                   # Compares classifier subtype with fusion report subtypes
│   ├── generaReporteHallazgosPrincipales.R # Main fusion report and RaScALL integration
│   ├── generaReporteHallazgosOtros.R       # Secondary fusions, SNVs, deletions, and expression report
│   └── reporte_variantes_panel.R           # Gene panel variant report with hg19 liftOver and CIViC
├── config/
│   ├── nextflow.config                     # Infrastructure configuration (Docker, workDir)
│   └── params.yaml                         # Workflow parameters (paths, threads, thresholds)
├── docker/
│   ├── Dockerfile                          # Main image (ariel-env)
│   ├── Rascall_Dockerfile                  # RaScALL image (rascall:1.0)
│   ├── Classifier_Dockerfile               # Classifier image (ariel-classifier:1.0)
│   ├── build_ariel.sh                      # Builds ariel-env
│   ├── build_rascall.sh                    # Builds rascall:1.0
│   └── build_classifier.sh                 # Builds ariel-classifier:1.0
├── modules/
│   └── modules.nf                          # Pipeline modules
├── scripts/
│   ├── generaParams.sh                     # Interactive config/params.yaml generator
│   ├── generaReferencias.sh                # Master reference installation script
│   ├── buildClassifierBundle.R             # Exports the trained model to a bundle for clasificaSubtipo.R
│   └── references/                         # Per-tool subscripts
│       ├── 01_cicero.sh
│       ├── 02_gencode.sh
│       ├── 03_star_index.sh
│       ├── 04_fusioncatcher_db.sh
│       └── 05_salmon_index.sh
├── main.nf                                 # Main workflow
└── run.sh                                  # Pipeline run script
```
