#!/usr/bin/env Rscript
################################################################################
# clasificaSubtipo.R
#
# Clasifica muestras de B-ALL en subtipos moleculares a partir de su expresion
# (TPM), usando un bundle de modelos pre-entrenados (ver
# scripts/buildClassifierBundle.R para el formato del bundle).
#
# Ensemble de 4 metodos (Joaquin, ClasificadorJoaquin v2):
#   A) Module score     (firmas limma up - down, z-score)        x 0.10
#   B) Random Forest    (ranger, calibracion isotonica OOB)      x 0.30
#   C) XGBoost          (multi:softprob)                         x 0.40
#   D) Nearest Centroid (Pearson -> softmax con temperatura)     x 0.20
#
# Cada muestra se normaliza sola contra la distribucion de referencia guardada
# (QN congelada), asi que el resultado no depende de las demas muestras de la
# corrida (con --module-norm=reference, el default).
#
# Uso:
#   clasificaSubtipo.R --tpm=expr_tpm.tsv --bundle=DIR [--samples=sheet.tsv]
#                      [--outdir=.] [--module-norm=reference|batch]
#
#   --tpm          Matriz genes x muestras en TPM (no log). Primera columna =
#                  simbolo HGNC. Ej.: tpm.tsv / expr_tpm.tsv de ExprClusters.
#   --bundle       Directorio con bundle.rds y xgb_model.ubj.
#   --samples      (opcional) Sample sheet TSV con columna "Sample"; solo se
#                  clasifican esas muestras. Sin el, se clasifican todas.
#   --outdir       Directorio de salida (default: directorio actual).
#   --module-norm  reference (default): z-score y umbrales del module score
#                  fijados en la referencia de entrenamiento.
#                  batch: comportamiento del script original (z-score entre
#                  las muestras de la corrida). Solo para comparar/regresion.
#
# Salida:
#   clasificacion_subtipos.csv  una fila por muestra (columnas como el
#                               ensemble_subtype_predictions.csv original, mas
#                               model_version, in_training y genes_faltantes)
################################################################################

suppressPackageStartupMessages({
  library(ranger)
  library(xgboost)
  library(preprocessCore)
})

# ── Argumentos ────────────────────────────────────────────────────────────────
parse_args <- function(args) {
  out <- list(outdir = ".", `module-norm` = "reference", samples = "")
  for (a in args) {
    if (!grepl("^--[^=]+=", a)) stop("Argumento no reconocido: ", a)
    k <- sub("^--([^=]+)=.*$", "\\1", a)
    out[[k]] <- sub("^--[^=]+=", "", a)
  }
  for (req in c("tpm", "bundle"))
    if (is.null(out[[req]]) || !nzchar(out[[req]])) stop("Falta --", req)
  if (!out$`module-norm` %in% c("reference", "batch"))
    stop("--module-norm debe ser 'reference' o 'batch'")
  out
}
opt <- parse_args(commandArgs(trailingOnly = TRUE))
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

# ── Bundle ────────────────────────────────────────────────────────────────────
b <- readRDS(file.path(opt$bundle, "bundle.rds"))
if (!identical(b$schema_version, 1L))
  stop("schema_version del bundle no soportado: ", b$schema_version)
xgb_model <- xgb.load(file.path(opt$bundle, "xgb_model.ubj"))

levs    <- b$subtype_levels
markers <- b$marker_genes
shared  <- b$shared_genes
P       <- b$params
message("Modelo: ", b$model_version, " (", length(levs), " subtipos, ",
        length(markers), " genes marcadores)")

# ── Entrada ───────────────────────────────────────────────────────────────────
tpm <- read.table(opt$tpm, sep = "\t", header = TRUE, row.names = 1,
                  check.names = FALSE, quote = "\"")
tpm <- as.matrix(tpm)
tpm[is.na(tpm)] <- 0

if (nzchar(opt$samples)) {
  ss   <- read.table(opt$samples, sep = "\t", header = TRUE, check.names = FALSE)
  keep <- unique(as.character(ss$Sample))
  miss <- setdiff(keep, colnames(tpm))
  if (length(miss))
    warning("Muestras del sample sheet ausentes en la matriz TPM: ",
            paste(miss, collapse = ", "))
  keep <- intersect(keep, colnames(tpm))
  if (!length(keep)) stop("Ninguna muestra del sample sheet esta en la matriz TPM.")
  tpm <- tpm[, keep, drop = FALSE]
}
samples <- colnames(tpm)
n       <- length(samples)
message("Muestras a clasificar: ", n)

tpm_log <- log2(tpm + 1)

# Genes de referencia que faltan -> 0 en log2(TPM+1)
missing_sh <- setdiff(shared, rownames(tpm_log))
if (length(missing_sh) > 0.2 * length(shared))
  stop(sprintf("Faltan %d de %d genes de referencia: revisa el formato de nombres (simbolo HGNC vs Ensembl).",
               length(missing_sh), length(shared)))
if (length(missing_sh)) {
  warning(sprintf("%d de %d genes de referencia no estan en la matriz; se rellenan con 0: %s",
                  length(missing_sh), length(shared),
                  paste(head(missing_sh, 20), collapse = ", ")))
  tpm_log <- rbind(tpm_log, matrix(0, length(missing_sh), n,
                                   dimnames = list(missing_sh, samples)))
}

# ── QN congelada contra la referencia ─────────────────────────────────────────
query_qn <- normalize.quantiles.use.target(tpm_log[shared, , drop = FALSE],
                                           target = b$qn_target)
dimnames(query_qn) <- list(shared, samples)

softmax_rows <- function(m) {
  e <- exp(m - apply(m, 1, max))
  e / rowSums(e)
}
top_gap <- function(m) apply(m, 1, function(x) {
  s <- sort(x, decreasing = TRUE); s[1] - s[2]
})

# ── A) Module score ───────────────────────────────────────────────────────────
vs <- b$valid_subtypes
score_mat <- vapply(vs, function(st) {
  up <- intersect(b$sig_genes[[st]]$up,   shared)
  dn <- intersect(b$sig_genes[[st]]$down, shared)
  s_up <- if (length(up)) colMeans(query_qn[up, , drop = FALSE]) else rep(0, n)
  s_dn <- if (length(dn)) colMeans(query_qn[dn, , drop = FALSE]) else rep(0, n)
  s_up - s_dn
}, numeric(n))
score_mat <- matrix(score_mat, nrow = n, dimnames = list(samples, vs))

if (opt$`module-norm` == "reference") {
  score_z <- sweep(sweep(score_mat, 2, b$module_ref$mean[vs]), 2,
                   b$module_ref$sd[vs], "/")
  gap_A     <- top_gap(score_z)
  gap_A_thr <- b$module_ref$gap_thr
} else {
  # Comportamiento original: z-score entre muestras de la corrida
  score_z <- if (n == 1) score_mat else
    matrix(apply(score_mat, 2, scale), nrow = n, dimnames = dimnames(score_mat))
  gap_A     <- top_gap(score_z)
  gap_A_thr <- quantile(gap_A, P$UNCLASS_GAP_QTLE, na.rm = TRUE)
}
pred_A <- vs[apply(score_z, 1, which.max)]
pred_A_final <- ifelse(gap_A < gap_A_thr, "Unclassified", pred_A)

mod_prob <- matrix(0, n, length(levs), dimnames = list(samples, levs))
mp <- softmax_rows(score_z)
for (st in intersect(vs, levs)) mod_prob[, st] <- mp[, st]

# ── Features para RF / XGB / NC ───────────────────────────────────────────────
query_X <- t(query_qn[markers, , drop = FALSE])
query_X <- matrix(query_X, nrow = n, dimnames = list(samples, markers))

# ── B) Random Forest + calibracion isotonica ──────────────────────────────────
rf_raw <- predict(b$rf_model, data = query_X)$predictions
rf_raw <- matrix(rf_raw, nrow = n, dimnames = list(samples, colnames(rf_raw)))
stopifnot(identical(colnames(rf_raw), levs))

apply_cal <- function(cal, p) {
  p  <- pmin(pmax(p, cal$min_p), cal$max_p)
  sf <- stepfun(cal$x, cal$y, right = cal$right)
  pmax(0, pmin(1, sf(p)))
}
rf_cal <- vapply(levs, function(st) apply_cal(b$rf_calibration[[st]], rf_raw[, st]),
                 numeric(n))
rf_cal <- matrix(rf_cal, nrow = n, dimnames = list(samples, levs))
rf_cal <- rf_cal / rowSums(rf_cal)

# ── C) XGBoost ────────────────────────────────────────────────────────────────
xgb_prob <- predict(xgb_model, xgb.DMatrix(query_X))
xgb_prob <- matrix(xgb_prob, nrow = n, ncol = length(levs),
                   byrow = is.null(dim(xgb_prob)),
                   dimnames = list(samples, levs))

# ── D) Nearest Centroid ───────────────────────────────────────────────────────
cor_mat <- cor(query_qn[markers, , drop = FALSE], b$centroids[markers, levs],
               method = "pearson")
# Temperatura ajustada en la referencia (bundle); 1 = script original
nc_temp <- if (is.null(P$NC_TEMPERATURE)) 1 else P$NC_TEMPERATURE
nc_prob <- softmax_rows(nc_temp * matrix(cor_mat, nrow = n, dimnames = list(samples, levs)))

# ── Ensemble + consenso ───────────────────────────────────────────────────────
ens <- rf_cal * P$W_RF + xgb_prob * P$W_XGB + nc_prob * P$W_NC + mod_prob * P$W_MOD
ens <- ens / rowSums(ens)

argmax <- function(m) levs[apply(m, 1, which.max)]
ensemble_class <- argmax(ens)
max_prob       <- apply(ens, 1, max)
rf_class  <- argmax(rf_cal)
xgb_class <- argmax(xgb_prob)
nc_class  <- argmax(nc_prob)

votes_A   <- ifelse(pred_A_final == "Unclassified", ensemble_class, pred_A_final)
n_agree   <- vapply(seq_len(n), function(i)
  max(table(c(rf_class[i], xgb_class[i], nc_class[i], votes_A[i]))), integer(1))
agreement <- c("No consensus", "No consensus", "2/4 agree", "3/4 agree", "All 4 agree")[n_agree + 1]

rf_unclass  <- apply(rf_cal, 1, max) < P$UNCLASS_PROB_THR
mod_unclass <- gap_A < gap_A_thr
rf_gap  <- top_gap(rf_cal)
xgb_gap <- top_gap(xgb_prob)

final_class <- ifelse(rf_unclass & mod_unclass, "Unclassified",
               ifelse(rf_unclass, xgb_class, ensemble_class))

consensus_basis <- ifelse(rf_unclass & mod_unclass, "Both RF+Module uncertain",
                   ifelse(rf_unclass, "RF uncertain - XGB used",
                   ifelse(mod_unclass, "Module uncertain - ensemble used",
                   ifelse(rf_class == xgb_class & rf_class == nc_class, "All ML agree",
                   ifelse(rf_class == xgb_class, "RF=XGB agree",
                   ifelse(xgb_class == nc_class, "XGB=NC agree",
                   ifelse(rf_gap >= xgb_gap, "RF wins (higher gap)",
                          "XGB wins (higher gap)")))))))

prob_cols <- function(m, prefix) {
  d <- as.data.frame(round(m, 4), check.names = FALSE)
  colnames(d) <- paste0(prefix, colnames(m))
  d
}

res <- data.frame(
  sample_id              = samples,
  ensemble_subtype       = final_class,
  XGBoost_prediction     = xgb_class,
  RF_prediction          = rf_class,
  NearestCentroid_pred   = nc_class,
  ModuleScore_prediction = pred_A_final,
  ensemble_max_prob      = round(max_prob, 4),
  confidence             = ifelse(max_prob >= P$ENSEMBLE_CONF_THR, "High", "Low"),
  model_agreement        = agreement,
  consensus_basis        = consensus_basis,
  in_training            = samples %in% b$training_samples$sample_id,
  genes_faltantes        = length(missing_sh),
  module_norm            = opt$`module-norm`,
  model_version          = b$model_version,
  check.names = FALSE, stringsAsFactors = FALSE
)
res <- cbind(res,
             prob_cols(rf_cal,   "RF_cal_p_"),
             prob_cols(xgb_prob, "XGB_p_"),
             prob_cols(nc_prob,  "NC_p_"),
             prob_cols(ens,      "Ensemble_p_"))

out_file <- file.path(opt$outdir, "clasificacion_subtipos.csv")
write.csv(res, out_file, row.names = FALSE)

if (any(res$in_training))
  warning(sum(res$in_training), " muestra(s) forman parte del entrenamiento del modelo: ",
          paste(samples[res$in_training], collapse = ", "))
message("Resumen:")
print(table(res$ensemble_subtype))
message("OK — ", out_file)
