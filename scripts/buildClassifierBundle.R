#!/usr/bin/env Rscript
################################################################################
# buildClassifierBundle.R
#
# Exporta el clasificador de subtipos de B-ALL (ensemble RF + XGBoost +
# Nearest Centroid + Module score) desde el cache de entrenamiento a un
# "bundle" compacto y autocontenido que usa bin/clasificaSubtipo.R.
#
# Se ejecuta UNA vez por version del modelo, fuera del pipeline.
#
# Uso:
#   buildClassifierBundle.R <cache_dir> <out_dir> [model_version] [nc_temperature]
#
#   cache_dir : directorio data_to_run/ del clasificador (ref_meta.rds,
#               qn_results.rds, limma_derived.rds, rf_models.rds,
#               xgb_results.rds)
#   out_dir   : directorio de salida del bundle
#   model_version : etiqueta libre (default: fecha de hoy, "sj-YYYYMMDD")
#   nc_temperature: "fit" (default) ajusta la temperatura del softmax del
#               Nearest Centroid en la referencia; un numero la fija
#               (1 = comportamiento del script original).
#
# Salida (out_dir/):
#   bundle.rds      : todo lo necesario para predecir (ver BUNDLE SCHEMA abajo)
#   xgb_model.ubj   : modelo XGBoost en formato portable (xgb.save)
#   training_manifest.tsv : muestras de entrenamiento (sample_id, subtype, source)
#   VERSION         : model_version, schema y md5 de los archivos
#
# BUNDLE SCHEMA (schema_version = 1)
#   El contrato entre entrenamiento y prediccion. Cualquier script de
#   entrenamiento futuro (p. ej. St. Jude + muestras propias, fase 4) debe
#   producir exactamente estos campos; clasificaSubtipo.R no sabe nada de
#   como se entreno.
#     schema_version, model_version, created
#     subtype_levels   : orden EXPLICITO de clases (columnas de RF/XGB/NC).
#                        No usar sort(): depende del locale.
#     valid_subtypes   : subtipos con firma valida para el module score
#     shared_genes     : genes usados en la normalizacion (QN)
#     qn_target        : distribucion objetivo de la QN congelada
#     marker_genes     : features de RF/XGB/NC (en este orden)
#     sig_genes        : list(subtipo = list(up, down)) para module score
#     centroids        : matriz marker_genes x subtype_levels (NC)
#     rf_model         : objeto ranger (probability = TRUE)
#     rf_calibration   : list(subtipo = list(x, y, right, min_p, max_p)):
#                        stepfun(x, y, right) isotonica sobre prob. OOB
#     module_ref       : estadisticos del module score en la referencia:
#                        mean, sd (por subtipo), gap_thr, gap_tertiles
#     params           : pesos del ensemble, umbrales y NC_TEMPERATURE
#                        (probabilidades NC = softmax(NC_TEMPERATURE * r);
#                        si falta se asume 1)
#     training_samples : data.frame(sample_id, subtype, source)
################################################################################

suppressPackageStartupMessages({
  library(ranger)
  library(xgboost)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2)
  stop("Uso: buildClassifierBundle.R <cache_dir> <out_dir> [model_version] [nc_temperature]")

cache_dir     <- path.expand(args[1])
out_dir       <- path.expand(args[2])
model_version <- if (length(args) >= 3) args[3] else
  paste0("sj-", format(Sys.Date(), "%Y%m%d"))
nc_temp_arg   <- if (length(args) >= 4) args[4] else "fit"

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

load_cache <- function(name) {
  p <- file.path(cache_dir, paste0(name, ".rds"))
  if (!file.exists(p)) stop("No se encuentra: ", p)
  message("  [LOAD] ", basename(p))
  readRDS(p)
}

# ── Parametros del ensemble (deben coincidir con los del entrenamiento) ──────
params <- list(
  W_RF              = 0.30,
  W_XGB             = 0.40,
  W_NC              = 0.20,
  W_MOD             = 0.10,
  ENSEMBLE_CONF_THR = 0.35,  # ensemble max prob < thr -> confidence "Low"
  UNCLASS_PROB_THR  = 0.25,  # RF max prob < thr -> RF incierto
  UNCLASS_GAP_QTLE  = 0.10   # cuantil del gap del module score -> incierto
)

# ── Referencia ────────────────────────────────────────────────────────────────
rm_cache   <- load_cache("ref_meta")
ref_meta   <- rm_cache$ref_meta
ref_labels <- unname(rm_cache$ref_labels)
rm(rm_cache); invisible(gc())

qn_cache <- load_cache("qn_results")
ref_qn   <- qn_cache$ref_qn
shared   <- qn_cache$shared
# Distribucion objetivo = cuantiles promedio de la QN conjunta original
# (misma formula que PREDICTION_datos_prueba_desde_cache.R, STEP 4)
qn_target <- rowMeans(apply(qn_cache$joint_qn, 2, sort))
rm(qn_cache); invisible(gc())

stopifnot(identical(colnames(ref_qn), ref_meta$SampleID),
          length(ref_labels) == ncol(ref_qn))

ld             <- load_cache("limma_derived")
sig_genes      <- ld$sig_genes
valid_subtypes <- ld$valid_subtypes
marker_genes   <- ld$marker_genes_rf

rc       <- load_cache("rf_models")
rf_model <- rc$rf_model
rf_oob   <- rc$rf_oob_model
rm(rc)

# Orden de clases: el del modelo ranger (= factor levels usados en el
# entrenamiento, que es el mismo orden de las etiquetas 0..K-1 de XGBoost).
subtype_levels <- rf_model$forest$levels
stopifnot(setequal(subtype_levels, unique(ref_labels)),
          identical(rf_oob$forest$levels, subtype_levels),
          identical(rf_model$forest$independent.variable.names, marker_genes))
message("  Clases (", length(subtype_levels), "): ",
        paste(subtype_levels, collapse = " | "))

xc        <- load_cache("xgb_results")
xgb_model <- xc$xgb_model

# ── Centroides (Nearest Centroid) ────────────────────────────────────────────
centroids <- vapply(subtype_levels, function(st)
  rowMeans(ref_qn[marker_genes, ref_labels == st, drop = FALSE]),
  numeric(length(marker_genes)))
rownames(centroids) <- marker_genes

# ── Temperatura del softmax del Nearest Centroid ─────────────────────────────
# Las correlaciones de Pearson con los centroides caen en un rango estrecho
# (~0.85-0.95), asi que softmax(r) da probabilidades casi uniformes (~1/13) y
# el NC no aporta al ensemble. Se ajusta T minimizando la log-verosimilitud
# multinomial de softmax(T * r) en la referencia, con centroides
# leave-one-out (la muestra no participa en el centroide de su propia clase)
# para no premiar el sobreajuste.
nc_loo_cor <- function(X, labels, levs) {
  n_k  <- as.numeric(table(factor(labels, levels = levs)))
  sums <- vapply(levs, function(k) rowSums(X[, labels == k, drop = FALSE]),
                 numeric(nrow(X)))
  cen_all <- sweep(sums, 2, n_k, "/")
  R <- t(vapply(seq_len(ncol(X)), function(i) {
    cen <- cen_all
    k   <- match(labels[i], levs)
    cen[, k] <- (sums[, k] - X[, i]) / (n_k[k] - 1)
    as.numeric(cor(X[, i], cen))
  }, numeric(length(levs))))
  colnames(R) <- levs
  R
}
if (nc_temp_arg == "fit") {
  R_loo <- nc_loo_cor(ref_qn[marker_genes, ], ref_labels, subtype_levels)
  y     <- cbind(seq_len(nrow(R_loo)), match(ref_labels, subtype_levels))
  nll   <- function(t) {
    z <- t * R_loo
    z <- z - apply(z, 1, max)
    -mean(z[y] - log(rowSums(exp(z))))
  }
  fit <- optimize(nll, c(0.1, 1000))
  params$NC_TEMPERATURE <- fit$minimum
  message(sprintf("  NC temperatura ajustada: %.1f (log-loss LOO %.3f; con T=1: %.3f; exactitud LOO %.3f)",
                  fit$minimum, fit$objective, nll(1),
                  mean(subtype_levels[apply(R_loo, 1, which.max)] == ref_labels)))
} else {
  params$NC_TEMPERATURE <- as.numeric(nc_temp_arg)
  stopifnot(is.finite(params$NC_TEMPERATURE), params$NC_TEMPERATURE > 0)
  message("  NC temperatura fija: ", params$NC_TEMPERATURE)
}

# ── Calibracion isotonica del RF (OOB), guardada como nudos x/y ──────────────
oob_preds <- rf_oob$predictions
colnames(oob_preds) <- subtype_levels
rf_calibration <- lapply(seq_along(subtype_levels), function(ci) {
  p   <- oob_preds[, ci]
  tb  <- as.integer(ref_labels == subtype_levels[ci])
  ord <- order(p)
  sf  <- as.stepfun(isoreg(p[ord], tb[ord]))
  # as.stepfun(isoreg) es continua por la derecha (right = TRUE): el valor en
  # (x[i-1], x[i]] es sf(x[i]); despues del ultimo nudo es sf(Inf).
  kx <- knots(sf)
  list(x = kx, y = c(sf(kx), sf(Inf)), right = TRUE,
       min_p = min(p), max_p = max(p))
})
names(rf_calibration) <- subtype_levels

# ── Estadisticos de referencia del module score ──────────────────────────────
# El script original z-scorea el module score ENTRE las muestras de la corrida
# y toma el umbral de "incierto" como cuantil de esa corrida, por lo que el
# resultado de una muestra depende de las demas. Aqui se fijan contra la
# referencia de entrenamiento para que cada muestra se clasifique sola.
module_raw <- function(mat) {
  vapply(valid_subtypes, function(st) {
    up <- intersect(sig_genes[[st]]$up,   rownames(mat))
    dn <- intersect(sig_genes[[st]]$down, rownames(mat))
    s_up <- if (length(up)) colMeans(mat[up, , drop = FALSE]) else rep(0, ncol(mat))
    s_dn <- if (length(dn)) colMeans(mat[dn, , drop = FALSE]) else rep(0, ncol(mat))
    s_up - s_dn
  }, numeric(ncol(mat)))
}
ref_scores <- module_raw(ref_qn[shared, ])
mod_mean   <- colMeans(ref_scores)
mod_sd     <- apply(ref_scores, 2, sd)
ref_z      <- sweep(sweep(ref_scores, 2, mod_mean), 2, mod_sd, "/")
ref_gap    <- apply(ref_z, 1, function(x) { s <- sort(x, decreasing = TRUE); s[1] - s[2] })
module_ref <- list(
  mean         = mod_mean,
  sd           = mod_sd,
  gap_thr      = unname(quantile(ref_gap, params$UNCLASS_GAP_QTLE)),
  gap_tertiles = unname(quantile(ref_gap, c(1/3, 2/3)))
)

training_samples <- data.frame(sample_id = ref_meta$SampleID,
                               subtype   = ref_labels,
                               source    = "StJude",
                               stringsAsFactors = FALSE)

bundle <- list(
  schema_version   = 1L,
  model_version    = model_version,
  created          = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
  r_version        = R.version.string,
  pkg_versions     = c(ranger = as.character(packageVersion("ranger")),
                       xgboost = as.character(packageVersion("xgboost"))),
  subtype_levels   = subtype_levels,
  valid_subtypes   = valid_subtypes,
  shared_genes     = shared,
  qn_target        = qn_target,
  marker_genes     = marker_genes,
  sig_genes        = sig_genes,
  centroids        = centroids,
  rf_model         = rf_model,
  rf_calibration   = rf_calibration,
  module_ref       = module_ref,
  params           = params,
  training_samples = training_samples
)

saveRDS(bundle, file.path(out_dir, "bundle.rds"))
invisible(xgb.save(xgb_model, file.path(out_dir, "xgb_model.ubj")))
write.table(training_samples, file.path(out_dir, "training_manifest.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

md5 <- tools::md5sum(file.path(out_dir, c("bundle.rds", "xgb_model.ubj")))
writeLines(c(paste0("model_version\t", model_version),
             paste0("schema_version\t", bundle$schema_version),
             paste0("created\t", bundle$created),
             paste0("md5_bundle.rds\t", md5[1]),
             paste0("md5_xgb_model.ubj\t", md5[2])),
           file.path(out_dir, "VERSION"))

message(sprintf("OK — bundle escrito en %s (%.1f MB)", out_dir,
                sum(file.size(file.path(out_dir, c("bundle.rds", "xgb_model.ubj")))) / 1024^2))
