#!/usr/bin/env Rscript
# reporte_variantes_panel.R
# Reporte de variantes restringido a un panel de genes, SIN filtro de ClinVar:
# incluye variantes de significado incierto y variantes que no estan en ClinVar.
#
# Parte de la tabla completa generada por tabla_variantes_completa.R
# (una fila por alelo alternativo, transcrito MANE Select si existe).
#
# Criterios:
#   - Genotipo no referencia (pasa_GT).
#   - Gen dentro del panel (si el archivo de genes esta vacio, no se filtra por gen).
#   - Impacto SnpEff HIGH o MODERATE, o ClinVar Pathogenic / Likely_pathogenic
#     (para no perder variantes patogenicas de impacto LOW/MODIFIER, p.ej. splicing).
#   - Se excluyen variantes clasificadas en ClinVar SOLO como Benign/Likely_benign
#     (polimorfismos germinales comunes). VUS, conflictivas y no reportadas se mantienen.
#
# Uso: reporte_variantes_panel.R <tabla_completa_tsv> <genes_txt> <output_tsv>
#   genes_txt: un simbolo HGNC por linea; lineas vacias y comentarios (#) se ignoran.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Uso: reporte_variantes_panel.R <tabla_completa_tsv> <genes_txt> <output_tsv>")

full_file   <- args[1]
genes_file  <- args[2]
output_file <- args[3]

impactos_incluidos <- c("HIGH", "MODERATE")
clnsig_patogenico  <- c("Pathogenic", "Likely_pathogenic")
clnsig_benigno     <- c("Benign", "Likely_benign")

out_cols <- c(
  "muestra", "gen", "transcrito", "es_MANE", "HGVS_c", "HGVS_p",
  "efecto", "impacto", "VAF_pct", "DP", "AO", "posicion",
  "CLNSIG", "CLNDN", "CLNREVSTAT"
)

# Panel de genes
genes <- trimws(sub("#.*", "", readLines(genes_file, warn = FALSE)))
genes <- unique(genes[nzchar(genes)])
if (length(genes)) {
  message("Panel: ", length(genes), " genes")
} else {
  message("Panel vacio: no se filtra por gen.")
}

full <- read.delim(full_file, colClasses = "character", na.strings = character(), quote = "")

write_out <- function(df) {
  write.table(df, output_file, sep = "\t", row.names = FALSE, quote = FALSE, na = "")
}

if (!nrow(full)) {
  message("Sin variantes.")
  write_out(as.data.frame(setNames(replicate(length(out_cols), character(), simplify = FALSE), out_cols)))
  quit(save = "no")
}

genes_no_encontrados <- setdiff(genes, full$gen)

clnsig_terms  <- strsplit(full$CLNSIG, "[/|,]")
es_patogenica <- vapply(clnsig_terms, function(t) any(t %in% clnsig_patogenico), logical(1))
solo_benigna  <- vapply(clnsig_terms, function(t) length(t) > 0 && all(t %in% clnsig_benigno), logical(1))

keep <- full$pasa_GT == "TRUE" &
  (!length(genes) | full$gen %in% genes) &
  (full$impacto %in% impactos_incluidos | es_patogenica) &
  !solo_benigna

panel <- full[keep, out_cols]
panel$CLNSIG[panel$CLNSIG == ""] <- "no_en_ClinVar"
panel <- panel[order(panel$gen, panel$posicion), ]

write_out(panel)

message("Listo. ", nrow(panel), " variantes del panel exportadas a:\n  ", output_file)
if (length(genes)) {
  message("Genes del panel sin ninguna variante en el VCF (", length(genes_no_encontrados), "): ",
          paste(genes_no_encontrados, collapse = ", "))
}
