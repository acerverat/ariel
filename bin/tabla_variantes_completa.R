#!/usr/bin/env Rscript
# tabla_variantes_completa.R
# Genera una tabla SIN FILTROS con todas las variantes del VCF anotado
# (FreeBayes + SnpEff ANN + SnpSift ClinVar / GRCh38).
#
# - Una fila por variante (una por alelo alternativo en sitios multialelicos).
# - Transcrito reportado: MANE Select si existe; si no, el de mayor impacto.
# - Columnas pasa_* / en_reporte / motivo_exclusion reproducen los filtros de
#   parse_vcf_freebayes.R para ver en que paso se pierde cada variante.
#
# Uso: tabla_variantes_completa.R <vcf_file> <mane_select_tsv> <output_tsv>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Uso: tabla_variantes_completa.R <vcf> <mane_select_tsv> <output_tsv>")

vcf_file    <- args[1]
mane_file   <- args[2]
output_file <- args[3]

# Mismas clasificaciones permitidas que parse_vcf_freebayes.R
clnsig_allowed <- c(
  "Conflicting_classifications_of_pathogenicity",
  "Likely_pathogenic",
  "Pathogenic",
  "Uncertain_significance",
  "association",
  "drug_response",
  "risk_factor"
)

impact_rank <- c(HIGH = 1, MODERATE = 2, LOW = 3, MODIFIER = 4)


# Carga los IDs MANE Select (sin version) desde el archivo de referencia
load_mane_select <- function(mane_file) {
  mane_raw <- read.table(
    mane_file, sep = "\t", header = TRUE,
    quote = "", comment.char = "", stringsAsFactors = FALSE, check.names = FALSE
  )
  colnames(mane_raw)[1] <- sub("^#", "", colnames(mane_raw)[1])
  nm_select <- mane_raw$RefSeq_nuc[mane_raw$MANE_status == "MANE Select"]
  sub("\\.\\d+$", "", nm_select)
}


# Extrae el valor de una clave del campo INFO (NA si no existe)
info_value <- function(info, key) {
  m <- regmatches(info, regexpr(paste0("(?:^|;)", key, "=\\K[^;]+"), info, perl = TRUE))
  if (length(m)) m else NA_character_
}


# Elige la anotacion ANN a reportar para un alelo:
# MANE Select (de mayor impacto si hay varias); si no, la de mayor impacto.
choose_ann <- function(entries, mane_set) {
  if (!length(entries)) return(NULL)
  tx      <- vapply(entries, function(f) f[7], character(1))
  impact  <- vapply(entries, function(f) f[3], character(1))
  rank    <- impact_rank[impact]
  rank[is.na(rank)] <- 5
  is_mane <- startsWith(tx, "NM_") & sub("\\.\\d+$", "", tx) %in% mane_set

  candidates <- if (any(is_mane)) which(is_mane) else seq_along(entries)
  best <- candidates[order(rank[candidates])][1]
  list(fields = entries[[best]], is_mane = is_mane[best])
}


mane_set <- load_mane_select(mane_file)

sample_name <- sub("_annotated\\.vcf$", "", basename(vcf_file))
message("Procesando: ", sample_name)

lines      <- readLines(vcf_file, warn = FALSE)
header_idx <- grep("^#CHROM", lines)[1]
col_names  <- strsplit(sub("^#", "", lines[header_idx]), "\t")[[1]]
data_lines <- lines[(header_idx + 1):length(lines)]
data_lines <- data_lines[nzchar(data_lines)]

out_cols <- c(
  "muestra", "cromosoma", "pos", "ref", "alt", "posicion", "QUAL",
  "GT", "DP", "RO", "AO", "VAF_pct",
  "gen", "efecto", "impacto", "transcrito", "es_MANE", "HGVS_c", "HGVS_p",
  "CLNSIG", "CLNDN", "CLNREVSTAT",
  "pasa_GT", "en_ClinVar", "pasa_CLNSIG", "en_reporte", "motivo_exclusion"
)

if (header_idx == length(lines) || !length(data_lines)) {
  message("  Sin variantes.")
  empty <- as.data.frame(setNames(replicate(length(out_cols), character(), simplify = FALSE), out_cols))
  write.table(empty, output_file, sep = "\t", row.names = FALSE, quote = FALSE)
  quit(save = "no")
}

vcf <- read.table(
  text = paste(data_lines, collapse = "\n"), sep = "\t", header = FALSE,
  quote = "", comment.char = "", stringsAsFactors = FALSE,
  col.names = col_names, colClasses = "character"
)
sample_col <- tail(col_names, 1)

all_rows <- lapply(seq_len(nrow(vcf)), function(i) {
  row <- vcf[i, ]

  # FORMAT / muestra
  fmt <- setNames(strsplit(row[[sample_col]], ":")[[1]], strsplit(row$FORMAT, ":")[[1]])
  gt  <- unname(fmt["GT"])
  dp  <- suppressWarnings(as.numeric(fmt["DP"]))
  ro  <- suppressWarnings(as.numeric(fmt["RO"]))

  alt_alleles <- strsplit(row$ALT, ",")[[1]]
  ao_vals <- suppressWarnings(as.numeric(strsplit(unname(fmt["AO"]), ",")[[1]]))
  if (length(ao_vals) != length(alt_alleles)) ao_vals <- rep(NA_real_, length(alt_alleles))

  # ClinVar (SnpSift)
  clnsig     <- info_value(row$INFO, "CLNSIG")
  clndn      <- info_value(row$INFO, "CLNDN")
  clnrevstat <- info_value(row$INFO, "CLNREVSTAT")

  # Filtros de sitio (mismos que parse_vcf_freebayes.R)
  gt_alleles  <- strsplit(gt, "[/|]")[[1]]
  pasa_gt     <- !all(gt_alleles %in% c("0", "."))
  en_clinvar  <- !is.na(clnsig)
  pasa_clnsig <- en_clinvar && any(strsplit(clnsig, "[/|]")[[1]] %in% clnsig_allowed)
  tiene_cuentas <- !is.na(ro) && !any(is.na(ao_vals))

  # Anotaciones SnpEff agrupadas por alelo
  ann <- info_value(row$INFO, "ANN")
  entries <- if (is.na(ann)) list() else
    Filter(function(f) length(f) >= 11, lapply(strsplit(ann, ",")[[1]], function(e) strsplit(e, "\\|")[[1]]))
  ann_alleles <- vapply(entries, function(f) f[1], character(1))

  rows <- lapply(seq_along(alt_alleles), function(k) {
    allele <- alt_alleles[k]
    ao     <- ao_vals[k]
    vaf    <- if (!is.na(ao) && !is.na(ro) && (ao + ro) > 0) round(ao / (ao + ro) * 100, 2) else NA_real_

    sel <- choose_ann(entries[ann_alleles == allele], mane_set)
    f   <- if (is.null(sel)) rep(NA_character_, 11) else sel$fields
    es_mane <- !is.null(sel) && sel$is_mane

    motivo <- if (!pasa_gt) "GT_0/0"
      else if (!en_clinvar) "sin_ClinVar"
      else if (!pasa_clnsig) "CLNSIG_no_permitido"
      else if (!tiene_cuentas) "sin_RO_AO"
      else if (is.null(sel)) "sin_ANN"
      else if (!es_mane) "no_MANE"
      else ""

    data.frame(
      muestra = sample_name, cromosoma = row$CHROM, pos = row$POS,
      ref = row$REF, alt = allele,
      posicion = paste(paste0(row$CHROM, ":", row$POS), row$REF, allele, sep = "_"),
      QUAL = row$QUAL, GT = gt, DP = dp, RO = ro, AO = ao, VAF_pct = vaf,
      gen = f[4], efecto = f[2], impacto = f[3], transcrito = f[7], es_MANE = es_mane,
      HGVS_c = f[10], HGVS_p = f[11],
      CLNSIG = clnsig, CLNDN = clndn, CLNREVSTAT = clnrevstat,
      pasa_GT = pasa_gt, en_ClinVar = en_clinvar, pasa_CLNSIG = pasa_clnsig,
      en_reporte = motivo == "", motivo_exclusion = motivo,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
})

result <- do.call(rbind, all_rows)[, out_cols]
write.table(result, output_file, sep = "\t", row.names = FALSE, quote = FALSE, na = "")

message("Listo. ", nrow(result), " variantes exportadas a:\n  ", output_file)
message("Resumen motivo_exclusion:")
tab <- table(ifelse(result$motivo_exclusion == "", "en_reporte", result$motivo_exclusion))
for (n in names(tab)) message(sprintf("  %-22s %d", n, tab[[n]]))
