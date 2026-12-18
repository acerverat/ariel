#!/usr/bin/env Rscript
# Compara el subtipo predicho por el clasificador de expresion con los subtipos
# que asigna el reporte de fusiones (hallazgos_principales / hallazgos_otros).
#
# args[1]: clasificacion_subtipos.csv  (SubtypeClassifier)
# args[2]: hallazgos_principales.csv   (FusionSummary)
# args[3]: hallazgos_otros.csv         (FusionSummary)
#
# Salida: comparacion_subtipos.csv (TSV), una fila por muestra.
suppressPackageStartupMessages(library(tidyverse))

args <- commandArgs(trailingOnly = TRUE)

# Subtipos del reporte que equivalen a cada subtipo del clasificador.
# Los subtipos sin equivalente (aneuploidias, iAMP21, IGH::CEBPD) no se definen
# por una fusion del reporte: quedan como "Sin equivalente en reporte" si el
# reporte no asigna subtipo, y "No" si asigna alguno en hallazgos principales.
# Coincide solo usa Subtipo_otros como respaldo; un subtipo que aparece solo en
# hallazgos otros no cuenta como discordancia.
equivalencias <- list(
  "DUX4r"                         = c("DUX4r"),
  "ETV6::RUNX1_ETV6::RUNX1-like"  = c("ETV6::RUNX1", "ETV6::RUNX1-Like"),
  "KMT2Ar"                        = c("KMT2Ar"),
  "MEF2Dr"                        = c("MEF2D"),
  "NUTM1r"                        = c("NUTM1r"),
  "PAX5Aa"                        = c("PAX5r"),
  "Ph_Ph-like"                    = c("BCR::ABL1", "Ph-like"),
  "TCF3::PBX1"                    = c("TCF3::PBX1"),
  "ZNF384r"                       = c("ZNF384r", "ZNF384-like")
)

# Separa "A; B, C" en un vector sin "-" ni vacios
separa <- function(x) {
  v <- str_split(coalesce(x, ""), "[;,]\\s*") |> unlist() |> str_trim()
  unique(v[v != "" & v != "-"])
}
junta <- function(v) if (length(v) == 0) "-" else paste(v, collapse = ", ")

message("Reading ", args[1])
clasif <- read.csv(args[1], check.names = FALSE) |>
  transmute(Muestra             = sample_id,
            Subtipo_clasificador = ensemble_subtype,
            Confianza            = confidence,
            Prob_ensemble        = round(ensemble_max_prob, 2),
            Acuerdo_modelos      = model_agreement)

message("Reading ", args[2])
principales <- read.table(args[2], header = TRUE, sep = "\t", quote = "",
                          colClasses = "character") |>
  rowwise() |>
  transmute(Muestra,
            Subtipo_reporte      = list(separa(c(Subtipo, Subtipo_Emergente))),
            Fusiones_principales = Fusion) |>
  ungroup()

message("Reading ", args[3])
otros <- read.table(args[3], header = TRUE, sep = "\t", quote = "",
                    colClasses = "character")
if (!"DUX4r_Rascall" %in% names(otros)) otros$DUX4r_Rascall <- "-"
otros <- otros |>
  group_by(Muestra) |>
  summarise(Subtipo_otros = list(setdiff(
              c(separa(Subtipo),
                if (any(DUX4r_Rascall != "-")) "DUX4r" else character()),
              character())),
            .groups = "drop")

comparacion <- clasif |>
  left_join(principales, by = "Muestra") |>
  left_join(otros, by = "Muestra") |>
  rowwise() |>
  mutate(
    equivalentes = list(equivalencias[[Subtipo_clasificador]] %||% character()),
    Subtipo_otros = list(setdiff(Subtipo_otros %||% character(), Subtipo_reporte %||% character())),
    Coincide = case_when(
      any(equivalentes %in% Subtipo_reporte)                  ~ "Si",
      any(equivalentes %in% Subtipo_otros)                    ~ "Si (hallazgos otros)",
      length(Subtipo_reporte) == 0 && length(equivalentes) == 0 ~ "Sin equivalente en reporte",
      length(Subtipo_reporte) == 0                            ~ "Sin subtipo en reporte",
      TRUE                                                    ~ "No"
    ),
    Subtipo_reporte = junta(Subtipo_reporte),
    Subtipo_otros   = junta(Subtipo_otros),
    Fusiones_principales = coalesce(Fusiones_principales, "-")
  ) |>
  ungroup() |>
  select(Muestra, Subtipo_clasificador, Confianza, Prob_ensemble, Acuerdo_modelos,
         Subtipo_reporte, Subtipo_otros, Fusiones_principales, Coincide)

write.table(comparacion, "comparacion_subtipos.csv", sep = "\t",
            row.names = FALSE, quote = FALSE)
message("Wrote comparacion_subtipos.csv (", nrow(comparacion), " muestras)")
