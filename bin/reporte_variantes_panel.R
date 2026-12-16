#!/usr/bin/env Rscript
# reporte_variantes_panel.R
# Reporte UNICO de la corrida con las variantes de un panel de genes, SIN filtro
# de ClinVar: incluye variantes de significado incierto y variantes que no estan
# en ClinVar. Las filas se ordenan por muestra (todas las variantes de la
# muestra 1, luego la muestra 2, etc.) y despues por gen y posicion.
#
# Parte de las tablas completas generadas por tabla_variantes_completa.R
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
# Anotacion adicional:
#   - posicion_hg19: coordenada convertida de hg38 a hg19 con la cadena de UCSC.
#   - CIViC_*: variantes de CIViC que coinciden por coordenada hg19 (chr/pos/ref/alt)
#     o por gen + cambio de proteina (p.ej. JAK2 V617F), con el resumen de su
#     evidencia clinica aceptada (niveles, tipos, enfermedades y terapias).
#
# Uso: reporte_variantes_panel.R <genes_txt> <civic_dir> <chain_hg38ToHg19> <output_tsv> <tabla_completa_tsv>...
#   genes_txt: un simbolo HGNC por linea; lineas vacias y comentarios (#) se ignoran.
#   civic_dir: directorio con VariantSummaries.tsv y ClinicalEvidenceSummaries.tsv.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) {
  stop("Uso: reporte_variantes_panel.R <genes_txt> <civic_dir> <chain> <output_tsv> <tabla_completa_tsv>...")
}

genes_file  <- args[1]
civic_dir   <- args[2]
chain_file  <- args[3]
output_file <- args[4]
full_files  <- args[-(1:4)]

impactos_incluidos <- c("HIGH", "MODERATE")
clnsig_patogenico  <- c("Pathogenic", "Likely_pathogenic")
clnsig_benigno     <- c("Benign", "Likely_benign")

panel_cols <- c(
  "muestra", "gen", "transcrito", "es_MANE", "HGVS_c", "HGVS_p",
  "efecto", "impacto", "VAF_pct", "DP", "AO", "posicion", "posicion_hg19",
  "CLNSIG", "CLNDN", "CLNREVSTAT"
)
civic_cols <- c(
  "CIViC_variante", "CIViC_coincidencia", "CIViC_n_evidencias", "CIViC_niveles",
  "CIViC_tipos_evidencia", "CIViC_enfermedades", "CIViC_terapias", "CIViC_url"
)
out_cols <- c(panel_cols, civic_cols)

read_tsv_chr <- function(f) {
  read.delim(f, colClasses = "character", na.strings = character(), quote = "", check.names = FALSE)
}

write_out <- function(df) {
  write.table(df, output_file, sep = "\t", row.names = FALSE, quote = FALSE, na = "")
}

uniq_paste <- function(x, sep = "; ") {
  x <- unique(x[!is.na(x) & nzchar(x)])
  if (length(x)) paste(x, collapse = sep) else ""
}


# ── Panel y tablas completas ───────────────────────────────────────────────────
genes <- trimws(sub("#.*", "", readLines(genes_file, warn = FALSE)))
genes <- unique(genes[nzchar(genes)])
if (length(genes)) message("Panel: ", length(genes), " genes") else message("Panel vacio: no se filtra por gen.")

full <- do.call(rbind, lapply(full_files, read_tsv_chr))
message("Tablas completas: ", length(full_files), " muestras, ", nrow(full), " variantes")

empty_out <- as.data.frame(setNames(replicate(length(out_cols), character(), simplify = FALSE), out_cols))
if (is.null(full) || !nrow(full)) {
  message("Sin variantes.")
  write_out(empty_out)
  quit(save = "no")
}

clnsig_terms  <- strsplit(full$CLNSIG, "[/|,]")
es_patogenica <- vapply(clnsig_terms, function(t) any(t %in% clnsig_patogenico), logical(1))
solo_benigna  <- vapply(clnsig_terms, function(t) length(t) > 0 && all(t %in% clnsig_benigno), logical(1))

keep <- full$pasa_GT == "TRUE" &
  (!length(genes) | full$gen %in% genes) &
  (full$impacto %in% impactos_incluidos | es_patogenica) &
  !solo_benigna

panel <- full[keep, ]
if (!nrow(panel)) {
  message("Ninguna variante pasa los filtros del panel.")
  write_out(empty_out)
  quit(save = "no")
}


# ── LiftOver hg38 -> hg19 ──────────────────────────────────────────────────────
# Lee una cadena UCSC y devuelve sus bloques alineados sin gaps (coordenadas 0-based).
read_chain <- function(path) {
  l <- readLines(gzfile(path))
  l <- l[nzchar(l)]
  is_h <- startsWith(l, "chain")
  hdr  <- do.call(rbind, strsplit(l[is_h], "[ \t]+"))
  cid  <- cumsum(is_h)[!is_h]
  p    <- strsplit(l[!is_h], "[ \t]+")
  size <- as.numeric(vapply(p, `[`, "", 1))
  dt   <- as.numeric(vapply(p, function(x) if (length(x) >= 3) x[2] else "0", ""))
  dq   <- as.numeric(vapply(p, function(x) if (length(x) >= 3) x[3] else "0", ""))
  prev <- function(x) ave(x, cid, FUN = function(v) c(0, head(cumsum(v), -1)))
  b <- data.frame(
    tName   = hdr[cid, 3],
    tStart  = as.numeric(hdr[cid, 6]) + prev(size + dt),
    size    = size,
    qName   = hdr[cid, 8],
    qSize   = as.numeric(hdr[cid, 9]),
    qStrand = hdr[cid, 10],
    qStart  = as.numeric(hdr[cid, 11]) + prev(size + dq),
    stringsAsFactors = FALSE
  )
  b[order(b$tName, b$tStart), ]
}

# Convierte posiciones 1-based; devuelve chrom, pos (1-based) y strand, NA si no mapea.
lift_pos <- function(chain, chrom, pos) {
  res <- data.frame(chrom = rep(NA_character_, length(pos)), pos = NA_real_, strand = NA_character_)
  for (ch in unique(chrom)) {
    b   <- chain[chain$tName == ch, ]
    idx <- which(chrom == ch)
    if (!nrow(b)) next
    p0 <- pos[idx] - 1
    i  <- findInterval(p0, b$tStart)
    ok <- i > 0
    ok[ok] <- p0[ok] < b$tStart[i[ok]] + b$size[i[ok]]
    j  <- i[ok]
    q0 <- b$qStart[j] + (p0[ok] - b$tStart[j])
    minus <- b$qStrand[j] == "-"
    res$chrom[idx[ok]]  <- b$qName[j]
    res$pos[idx[ok]]    <- ifelse(minus, b$qSize[j] - q0, q0 + 1)
    res$strand[idx[ok]] <- b$qStrand[j]
  }
  res
}

revcomp <- function(s) {
  vapply(s, function(x) paste(rev(strsplit(chartr("ACGTacgt", "TGCAtgca", x), "")[[1]]), collapse = ""), "")
}

message("Leyendo cadena de liftOver: ", chain_file)
chain <- read_chain(chain_file)

pos38 <- as.numeric(panel$pos)
ini   <- lift_pos(chain, panel$cromosoma, pos38)
# En cadenas de hebra "-" el inicio de la variante en hg19 corresponde a la ultima base de REF en hg38.
fin   <- lift_pos(chain, panel$cromosoma, pos38 + nchar(panel$ref) - 1)
minus <- !is.na(ini$strand) & ini$strand == "-"

panel$chrom19 <- ini$chrom
panel$pos19   <- ifelse(minus, fin$pos, ini$pos)
panel$ref19   <- ifelse(minus, revcomp(panel$ref), panel$ref)
panel$alt19   <- ifelse(minus, revcomp(panel$alt), panel$alt)
mapped        <- !is.na(panel$pos19) & !(minus & is.na(fin$pos))
panel$posicion_hg19 <- ifelse(
  mapped,
  paste(paste0(panel$chrom19, ":", format(panel$pos19, scientific = FALSE, trim = TRUE)), panel$ref19, panel$alt19, sep = "_"),
  "no_mapea"
)
message("LiftOver hg19: ", sum(mapped), "/", nrow(panel), " variantes convertidas")


# ── CIViC ──────────────────────────────────────────────────────────────────────
aa3 <- c(Ala = "A", Arg = "R", Asn = "N", Asp = "D", Cys = "C", Gln = "Q", Glu = "E",
         Gly = "G", His = "H", Ile = "I", Leu = "L", Lys = "K", Met = "M", Phe = "F",
         Pro = "P", Ser = "S", Thr = "T", Trp = "W", Tyr = "Y", Val = "V", Ter = "*", Sec = "U")

# p.Val617Phe -> V617F (nomenclatura de CIViC)
prot_1letra <- function(hgvs_p) {
  x <- sub("^p\\.", "", gsub("[()]", "", hgvs_p))
  for (k in names(aa3)) x <- gsub(k, aa3[[k]], x, fixed = TRUE)
  toupper(x)
}

civic_version <- if (file.exists(file.path(civic_dir, "VERSION"))) readLines(file.path(civic_dir, "VERSION"), warn = FALSE)[1] else "desconocida"
message("CIViC: version ", civic_version)

cv <- read_tsv_chr(file.path(civic_dir, "VariantSummaries.tsv"))
ev <- read_tsv_chr(file.path(civic_dir, "ClinicalEvidenceSummaries.tsv"))
ev <- ev[ev$evidence_status == "accepted", ]

# Resumen de evidencia por perfil molecular
ev_split <- split(ev, ev$molecular_profile_id)
ev_sum <- do.call(rbind, lapply(names(ev_split), function(id) {
  e <- ev_split[[id]]
  niv <- table(e$evidence_level)
  data.frame(
    mp_id       = id,
    n           = nrow(e),
    niveles     = paste(paste0(names(niv), ":", as.integer(niv)), collapse = ","),
    tipos       = uniq_paste(e$evidence_type),
    enfermedades = uniq_paste(e$disease),
    terapias    = uniq_paste(unlist(strsplit(e$therapies, ","))),
    stringsAsFactors = FALSE
  )
}))

cv$key_coord <- ifelse(nzchar(cv$chromosome) & nzchar(cv$start) & nzchar(cv$reference_bases) & nzchar(cv$variant_bases),
                       paste(sub("^chr", "", cv$chromosome), cv$start, cv$reference_bases, cv$variant_bases, sep = "_"), NA)
cv$key_prot  <- paste(cv$gene, toupper(cv$variant), sep = "_")

panel$key_coord <- ifelse(mapped, paste(sub("^chr", "", panel$chrom19), format(panel$pos19, scientific = FALSE, trim = TRUE), panel$ref19, panel$alt19, sep = "_"), NA)
panel$key_prot  <- ifelse(nzchar(panel$HGVS_p), paste(panel$gen, prot_1letra(panel$HGVS_p), sep = "_"), NA)

civic_annot <- lapply(seq_len(nrow(panel)), function(i) {
  by_coord <- which(!is.na(cv$key_coord) & cv$key_coord == panel$key_coord[i])
  by_prot  <- which(cv$key_prot == panel$key_prot[i])
  hits <- unique(c(by_coord, by_prot))
  if (!length(hits)) return(setNames(as.list(rep("", length(civic_cols))), civic_cols))
  h  <- cv[hits, ]
  es <- ev_sum[match(h$single_variant_molecular_profile_id, ev_sum$mp_id), ]
  list(
    CIViC_variante        = uniq_paste(paste(h$gene, h$variant), " | "),
    CIViC_coincidencia    = uniq_paste(c(if (length(by_coord)) "coordenada_hg19", if (length(by_prot)) "proteina"), ","),
    CIViC_n_evidencias    = as.character(sum(es$n, na.rm = TRUE)),
    CIViC_niveles         = uniq_paste(es$niveles, " | "),
    CIViC_tipos_evidencia = uniq_paste(unlist(strsplit(es$tipos, "; "))),
    CIViC_enfermedades    = uniq_paste(unlist(strsplit(es$enfermedades, "; "))),
    CIViC_terapias        = uniq_paste(unlist(strsplit(es$terapias, "; "))),
    CIViC_url             = uniq_paste(h$variant_civic_url, " | ")
  )
})
panel <- cbind(panel, do.call(rbind.data.frame, civic_annot))
message("CIViC: ", sum(nzchar(panel$CIViC_variante)), " variantes con coincidencia")


# ── Salida: una sola tabla ordenada por muestra ───────────────────────────────
panel$CLNSIG[panel$CLNSIG == ""] <- "no_en_ClinVar"
panel <- panel[order(panel$muestra, panel$gen, pos38), out_cols]
write_out(panel)

message("Listo. ", nrow(panel), " variantes de ", length(unique(panel$muestra)),
        " muestras exportadas a:\n  ", output_file)
if (length(genes)) {
  sin_var <- setdiff(genes, panel$gen)
  message("Genes del panel sin variantes reportadas (", length(sin_var), "): ", paste(sin_var, collapse = ", "))
}
