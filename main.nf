/*
 * Flujo de trabajo 
 * En este archivo se ejecutan los metodos de busqueda de fusiones:
 * -RNApeg
 * -Cicero
 * -Arriba
 * -FusionCatcher
 * -Rascall
 * Cuantifica con Salmon.
 * 
 * Expresion Cluster genera clusters, matriz de TPMs y log2TPM
 * SubtypeClassifier predice el subtipo molecular a partir de la expresion
 */
nextflow.enable.dsl=2


include {
          STAR_aligner;
          RNApeg;
          Cicero;
          Salmon;
          ExprClusters;
          Arriba;
          FusionCatcher;
	        Fungi;
	        Rascall;
          SubtypeClassifier;
          SubtypeComparison;
          FreeBayes;
          SnpEff;
          ParseVCF;
          VariantPanel;
          FusionSummary;
          FastQC as FastQC_before;
          FastQC as FastQC_after;
          Fastp;
          MultiQC as MultiQC_before;
          MultiQC as MultiQC_after;
          } from './modules/modules.nf'

workflow {

  
  /*
   * Genera el canal "fqs_ch" a partir del archivo ".tsv", 
   * contiene las columnas "Sample", "R1" y "R2".  
  */
  fqs_ch = Channel.fromPath(file(params.runSampleSheet))
  				.splitCsv(header: true, sep: '\t')
  				.map { sample -> [sample["Sample"], file(sample["R1"]), file(sample["R2"])]}
  
  // Control de calidad antes del filtrado
  FastQC_before(fqs_ch, "beforeTrimm")

  // MultiQC para lecturas sin filtrar
  MultiQC_before(FastQC_before.out.qc.collect(), params.resultsDir+"/qc/beforeTrimm")

  // Eliminacion de adaptadores y filtrado de calidad
  Fastp(fqs_ch)

  // Control de calidad despues del filtrado
  FastQC_after(Fastp.out.reads, "afterTrimm")

  // Salmon cuantifica las muestras.
  Salmon(params.referenceDir, Fastp.out.reads)

  // "salmon_ch" espera a obtener todos los archivos de expresion para ExprCluster
  salmon_ch = Salmon.out.sf.collect()

  // ExprClusters genera la matriz de expresion
  ExprClusters(params.runSampleSheet, salmon_ch,
               file("${params.referenceDir}/geneId_transcriptId_geneName.tsv"),
               params.tpmPanel)

  // Clasificador de subtipos por expresion. Se omite si no existe el bundle
  // del modelo (scripts/references/09_clasificador.sh).
  classifier_dir = file(params.classifierDir ?: "${params.referenceDir}/clasificador")
  run_classifier = classifier_dir.resolve('bundle.rds').exists()
  if (run_classifier) {
    SubtypeClassifier(params.runSampleSheet, ExprClusters.out.tpm, classifier_dir)
  } else {
    log.warn "Clasificador de subtipos omitido: no se encontro ${classifier_dir}/bundle.rds"
  }

  // RaScALL identica eventos de ALL
  Rascall(Fastp.out.reads)

  // Alineamiento
  STAR_aligner(params.referenceDir, params.threadsSTAR, Fastp.out.reads)

  // LLamado de variantes
  FreeBayes(params.referenceDir, STAR_aligner.out.BAM)

  // Anotacion de variantes 
  SnpEff(FreeBayes.out.vcf)

  // ParseVCF genera el reporte de variantes MANE Select con clasificacion ClinVar
  // y la tabla completa sin filtros.
  ParseVCF(file("${params.referenceDir}/snpeff_db/MANE_select.tsv"), SnpEff.out.vcf)

  // VariantPanel junta las tablas completas de todas las muestras en un solo reporte
  // del panel de genes (params.variantGenes) con coordenada hg19 y anotacion de CIViC.
  VariantPanel(file(params.variantGenes),
               file("${params.referenceDir}/civic"),
               file("${params.referenceDir}/liftover/hg38ToHg19.over.chain.gz"),
               ParseVCF.out.full_table.map { sample, tsv -> tsv }.collect())

  // Prerequisito para Cicero
  RNApeg(params.referenceDir,STAR_aligner.out.BAM)
  
  // RNApeg + STAR 
  cicero_ch = STAR_aligner.out.BAM
    .join(RNApeg.out.junctions)
  
  // Llamado de fusiones
  Cicero(params.referenceDir,cicero_ch)
  
  // Llamado de fusiones
  Arriba(params.referenceDir,STAR_aligner.out.BAM)

  // Llamado de fusiones
  FusionCatcher(params.referenceDir, Fastp.out.reads)

  // Cicero + Arriba + FusionCatcher
  fusions_ch = Cicero.out.fusions
                     .concat(Arriba.out.fusions, FusionCatcher.out.fusions)
                     .collect()

  // Fungi genera el input-list.txt, analiza y genera un consenso de las fusiones.
  Fungi(fusions_ch)
   
  // Colecta los CSVs de RaScALL como path para que Nextflow los monte en el contenedor.
  rascall_ch = Rascall.out.results.map { sample, files -> files }.flatten().collect()

  // FusionSummary genera un reporte usando los reportes de Cicero, Arriba, FusionCatcher y Rascall.
  FusionSummary(params.runSampleSheet,Fungi.out.bp,rascall_ch,ExprClusters.out.clusters)

  // Tabla comparativa: subtipo del clasificador vs. subtipos del reporte de fusiones.
  if (run_classifier) {
    SubtypeComparison(SubtypeClassifier.out.predictions,
                      FusionSummary.out.principales, FusionSummary.out.otros)
  }

  // MultiQC final: FastQC (antes y despues) + Fastp + STAR
  reports_ch = FastQC_before.out.qc
                 .mix(FastQC_after.out.qc)
                 .mix(Fastp.out.json)
                 .mix(STAR_aligner.out.logs)
                 .collect()

  MultiQC_after(reports_ch, params.resultsDir+"/qc/afterTrimm")

}
