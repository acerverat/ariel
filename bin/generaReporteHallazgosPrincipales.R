#!/usr/bin/env Rscript
library(vroom)
library(tidyverse)

args <- commandArgs(trailingOnly = TRUE)
# args[1]: sample sheet (TSV)
# args[2]: bp_consensus_report.tsv
# args[3]: directorio de resultados de RaScALL

make_canonical <- function(fusion) {
  g1 <- sub("--.*", "", fusion)
  g2 <- sub(".*--", "", fusion)
  paste(pmin(g1, g2), pmax(g1, g2), sep = "--")
}

# Orientacion estandar (gen 5' -- gen 3') de fusiones conocidas. Cuando un evento
# se detecta en ambas direcciones se muestra esta; si no aplica ninguna regla se
# muestra la direccion con mas metodos y luego mas lecturas. Reglas, en orden:
#   1. pares explicitos
#   2. genes que en LLA-B van del lado 3' (el otro gen va primero)
#   3. genes que en LLA-B van del lado 5'
# RUNX1 no esta en la lista 3' porque en RUNX1::RUNX1T1 (LMA) va en 5'.
standard_pairs <- c("ETV6--RUNX1")
genes_3prime <- c("ABL1", "ABL2", "CEBPE", "CRLF2", "CSF1R", "DUX4", "EPOR", "HLF",
                  "IL3", "JAK2", "NTRK3", "NUTM1", "PBX1", "PDGFRA", "PDGFRB",
                  "ZNF362", "ZNF384")
genes_5prime_regex <- "^(BCR|EBF1|IGH.*|KMT2A|MEF2D|P2RY8|PAX5|TCF3|TCF4)$"

standard_name <- function(fusion) {
  g1  <- sub("--.*", "", fusion)
  g2  <- sub(".*--", "", fusion)
  rev <- paste(g2, g1, sep = "--")
  in3 <- function(g) g %in% genes_3prime
  in5 <- function(g) grepl(genes_5prime_regex, g)
  case_when(
    fusion %in% standard_pairs ~ fusion,
    rev    %in% standard_pairs ~ rev,
    in3(g2) & !in3(g1)         ~ fusion,
    in3(g1) & !in3(g2)         ~ rev,
    in5(g1) & !in5(g2)         ~ fusion,
    in5(g2) & !in5(g1)         ~ rev,
    .default = NA_character_
  )
}

# Lista de metodos con codigo de direccion, relativo a la fusion mostrada
# (la primera de `fusions`):
#   D = solo la direccion mostrada, R = solo la reciproca, A = ambas
method_codes <- function(fusions, methods) {
  split_m <- function(x) trimws(unlist(strsplit(x, ",")))
  shown <- split_m(methods[fusions == fusions[1]])
  other <- split_m(methods[fusions != fusions[1]])
  all_m <- sort(unique(c(shown, other)))
  code  <- ifelse(all_m %in% shown & all_m %in% other, "A",
                  ifelse(all_m %in% shown, "D", "R"))
  paste0(all_m, " (", code, ")", collapse = ", ")
}

###### Read inputs

# Sample sheet
message("Reading ", args[1])
samples <- read.table(args[1], header = TRUE, sep = "\t")

# bp_consensus
message("Reading ", args[2])
bp <- read.table(args[2], header = TRUE, sep = "\t")

# RaScALL
message("Reading from folder: ", args[3])
Rascall_Folder <- args[3]

Rascall_file_names <- list.files(Rascall_Folder,
                                 pattern = "_final_variants.csv",
                                 recursive = TRUE,
                                 full.names = FALSE)

rascall_cols <- c("File", "Target_Type", "Alteration", "Type")

if (length(Rascall_file_names) == 0) {
  message("Warning: no _final_variants.csv files found in ", Rascall_Folder)
  Rascall.data <- setNames(as.data.frame(matrix(nrow = 0, ncol = length(rascall_cols))), rascall_cols)
} else {
  Rascall.data <- vroom(
    file.path(Rascall_Folder, Rascall_file_names),
    col_select = any_of(rascall_cols)
  )
  missing_cols <- setdiff(rascall_cols, names(Rascall.data))
  if (length(missing_cols) > 0) {
    message("Warning: columnas faltantes en resultados de RaScALL: ", paste(missing_cols, collapse = ", "))
    for (col in missing_cols) Rascall.data[[col]] <- NA_character_
  }
}

# Create fusion table from RaScALL
Fusion.Rascall <- Rascall.data |>
  filter(grepl("Fusion", Target_Type), !is.na(Alteration)) |>
  filter(!grepl("-NA$|^NA-|--NA|NA--", Alteration)) |>
  select(-Target_Type) |>
  rename(Sample = File, FusionName = Alteration) |>
  mutate(
    FusionName = gsub("-", "--", FusionName),
    Lista_Metodos_Fusiones = "RaScALL"
  ) |>
  select(FusionName, Sample, Lista_Metodos_Fusiones)

# Colapsa las dos direcciones de un mismo evento (A--B y B--A) en una fila.
# Se muestra la orientacion estandar si se detecto; si no, la de mas metodos y
# luego mas lecturas. Metodos_count es la union de metodos de ambas direcciones
# y Methods_list lleva el codigo D/R/A por metodo. Punto de corte, lecturas y
# additional_info son de la direccion mostrada; la reciproca queda en
# additional_info_reciproca.
bp_collapsed <- bp |>
  filter(!grepl("^NA--|--NA$", FusionName),
         !grepl("\\(|,", FusionName)) |>
  mutate(canonical = make_canonical(FusionName),
         es_estandar = FusionName == coalesce(standard_name(FusionName), "")) |>
  group_by(canonical, Sample) |>
  arrange(desc(es_estandar), desc(Methods_count), desc(Supporting_reads), .by_group = TRUE) |>
  mutate(
    reversed_also_present     = n() > 1,
    additional_info_reciproca = if (n() > 1) paste(additional_info[-1], collapse = "|") else NA_character_,
    Methods_count             = length(unique(trimws(unlist(strsplit(Methods_list, ","))))),
    Methods_list              = method_codes(FusionName, Methods_list)
  ) |>
  slice(1) |>
  ungroup() |>
  select(-canonical, -es_estandar)

# Orientation lookup from bp_collapsed
bp_orientation <- bp_collapsed |>
  mutate(canonical = make_canonical(FusionName)) |>
  select(canonical, Sample, FusionName_bp = FusionName)

# Deduplicate Fusion.Rascall, using bp_collapsed orientation where available
rascall_dedup <- Fusion.Rascall |>
  mutate(canonical = make_canonical(FusionName)) |>
  group_by(canonical, Sample) |>
  summarise(
    reversed_also_present_rascall = n() > 1,
    Lista_Metodos_Fusiones = first(Lista_Metodos_Fusiones),
    FusionName_fallback = first(FusionName),
    .groups = "drop"
  ) |>
  left_join(bp_orientation, by = c("canonical", "Sample")) |>
  mutate(FusionName = coalesce(FusionName_bp,
                               standard_name(FusionName_fallback),
                               FusionName_fallback)) |>
  select(-FusionName_bp, -FusionName_fallback)

emerging_patterns <- c(
  "DUX4r"       = "IGH[^-]*--DUX4|DUX4--IGH[^-]*|ERG--DUX4|DUX4--ERG",
  "MEF2D"       = "MEF2D",
  "ZNF384r"     = "ZNF384",
  "ZNF384-like" = "SMARCA2--ZNF362|ZNF362--SMARCA2|TAF15--ZNF362|ZNF362--TAF15",
  "BCL/MYC"     = "BCL6|BCL2|MYC",
  "NUTM1r"      = "NUTM1",
  "IKZF1r"      = "IKZF1",
  "PAX5r"       = "PAX5",
  "CREBBPr"     = "CREBBP",
  "IGH--CEBPE"  = "IGH[^-]*--CEBPE|CEBPE--IGH[^-]*"
)

# Integrate bp_collapsed and rascall_dedup
integrated <- full_join(
  rascall_dedup |> rename(FusionName_rascall = FusionName),
  bp_collapsed |>
    mutate(canonical = make_canonical(FusionName)) |>
    rename(FusionName_bp = FusionName),
  by = c("canonical", "Sample")
) |>
  mutate(
    FusionName = coalesce(FusionName_rascall, FusionName_bp),
    reversed_also_present = coalesce(reversed_also_present, FALSE) | coalesce(reversed_also_present_rascall, FALSE),
    Methods_count = case_when(
      !is.na(FusionName_rascall) & !is.na(FusionName_bp) ~ Methods_count + 1L,
      !is.na(FusionName_rascall) & is.na(FusionName_bp)  ~ 1L,
      TRUE ~ Methods_count
    ),
    Methods_list = case_when(
      !is.na(FusionName_rascall) & !is.na(FusionName_bp) ~ paste(Methods_list, Lista_Metodos_Fusiones, sep = ", "),
      !is.na(FusionName_rascall) & is.na(FusionName_bp)  ~ Lista_Metodos_Fusiones,
      TRUE ~ Methods_list
    )
  ) |>
  select(-canonical, -FusionName_rascall, -FusionName_bp,
         -Lista_Metodos_Fusiones, -reversed_also_present_rascall) |>
  relocate(FusionName, Sample)

###### Build output table

# Annotate with subtype and SR columns before splitting
hallazgos_annotated <- integrated |>
  mutate(
    Subtipo = case_when(
      grepl("BCR--ABL1|ABL1--BCR", FusionName)                      ~ "BCR::ABL1",
      grepl("ETV6--RUNX1|RUNX1--ETV6", FusionName)                  ~ "ETV6::RUNX1",
      grepl("TCF3--PBX1|PBX1--TCF3", FusionName)                    ~ "TCF3::PBX1",
      grepl("TCF3--HLF|HLF--TCF3|TCF4--HLF|HLF--TCF4", FusionName)  ~ "TCF3::HLF",
      grepl("IGH[^-]*--IL3|IL3--IGH[^-]*", FusionName)              ~ "IGH::IL3",
      grepl("KMT2A", FusionName)                                    ~ "KMT2Ar",
      grepl("CRLF2|JAK2|ABL|CSF1R|EPOR|PDGFRB|PDGFRA|USP9X--DDX3X|DDX3X--USP9X", FusionName) ~ "Ph-like",
      grepl("ETV6", FusionName)                                     ~ "ETV6::RUNX1-Like",
      .default = "-"
    ),
    Subtipo_Emergente = map_chr(FusionName, \(fn) {
      matched <- names(emerging_patterns)[sapply(emerging_patterns, grepl, x = fn)]
      if (length(matched) == 0) "-" else paste(matched, collapse = ", ")
    }),
    SR_Arriba        = str_extract(additional_info, "(?<=arriba:SR=)\\d+") |> replace_na("-"),
    SR_Cicero        = str_extract(additional_info, "(?<=cicero:SR=)\\d+") |> replace_na("-"),
    SR_Fusioncatcher = str_extract(additional_info, "(?<=fusioncatcher:SR=)\\d+") |> replace_na("-"),
    # Evidencia de ambas direcciones (la mostrada primero) para clasificar
    info_ambas = paste(coalesce(additional_info, ""), coalesce(additional_info_reciproca, ""), sep = "|"),
    es_principal = grepl("RaScALL", coalesce(Methods_list, "")) |
                   coalesce(Methods_count, 0L) >= 3 |
                   (coalesce(Methods_count, 0L) >= 2 & (Subtipo != "-" | Subtipo_Emergente != "-")) |
                   (coalesce(Supporting_reads, 0L) >= 10 & (Subtipo != "-" | Subtipo_Emergente != "-")) |
                   (coalesce(Supporting_reads, 0L) >= 10 &
                    (grepl("cicero:[^|]*,HQ,", info_ambas) |
                     grepl("arriba:[^|]*confidence=high", info_ambas))) |
                   grepl("fusioncatcher:SR=\\d{2,}", info_ambas) |
                   grepl("cicero:[^|]*,medal=4,", info_ambas)
  )

# Helper to apply final column selection and Spanish names
final_cols <- function(df) {
  df |> select(
    Muestra          = Sample,
    Fusion           = FusionName,
    Metodos          = Methods_list,
    Subtipo,
    Subtipo_Emergente,
    Punto_de_corte   = best_bp,
    SR_Arriba,
    SR_Cicero,
    SR_Fusioncatcher
  )
}

hallazgos_principales <- hallazgos_annotated |> filter(es_principal) |> final_cols() |>
  group_by(Muestra) |>
  summarise(
    across(c(Subtipo, Subtipo_Emergente), ~ {
      vals <- unique(.x[.x != "-"])
      if (length(vals) == 0) "-" else paste(vals, collapse = "; ")
    }),
    across(!c(Subtipo, Subtipo_Emergente), ~ paste(.x, collapse = "; ")),
    .groups = "drop"
  )

# Add samples from the sample sheet that have no fusions at all
missing_samples <- setdiff(samples$Sample, hallazgos_principales$Muestra)
if (length(missing_samples) > 0) {
  empty_rows <- tibble(
    Muestra           = missing_samples,
    Fusion            = "-",
    Metodos           = "-",
    Subtipo           = "-",
    Subtipo_Emergente = "-",
    Punto_de_corte    = "-",
    SR_Arriba         = "-",
    SR_Cicero         = "-",
    SR_Fusioncatcher  = "-"
  )
  hallazgos_principales <- bind_rows(hallazgos_principales, empty_rows)
}

# fusiones_otras keeps extra filtering columns needed by generaReporteHallazgosOtros.R
fusiones_otras <- hallazgos_annotated |>
  filter(!es_principal) |>
  mutate(
    # medalla mas alta de Cicero en cualquiera de las dos direcciones
    Cicero_medal      = map_int(str_extract_all(info_ambas, "(?<=medal=)\\d+"),
                                \(m) if (length(m) == 0) NA_integer_ else max(as.integer(m))),
    Arriba_confidence = str_extract(info_ambas, "arriba:[^|]*") |>
                         str_extract("(?<=confidence=)\\w+")
  ) |>
  select(
    Muestra          = Sample,
    Fusion           = FusionName,
    Metodos          = Methods_list,
    Subtipo,
    Subtipo_Emergente,
    Punto_de_corte   = best_bp,
    SR_Arriba,
    SR_Cicero,
    SR_Fusioncatcher,
    Supporting_reads,
    Cicero_medal,
    Arriba_confidence,
    annotations
  )

# reporteExtenso: una fila por fusion (sin colapsar por muestra), con todas las
# columnas disponibles de bp_consensus/RaScALL. Aqui se escriben las fusiones
# que entraron a hallazgos_principales; generaReporteHallazgosOtros.R lee este
# mismo archivo y le agrega las que entraron a hallazgos_otros.
reporteExtenso <- hallazgos_annotated |>
  filter(es_principal) |>
  mutate(Categoria = "Principal") |>
  select(-es_principal, -info_ambas) |>
  rename(Muestra = Sample, Fusion = FusionName, Metodos = Methods_list, Punto_de_corte = best_bp) |>
  relocate(Muestra, Fusion, Categoria)

write.table(hallazgos_principales, "hallazgos_principales.csv", sep = "\t", row.names = FALSE, quote = FALSE)
write.table(fusiones_otras,        "fusiones_otras.csv",        sep = "\t", row.names = FALSE, quote = FALSE)
write.table(Rascall.data,          "rascall_data.csv",          sep = "\t", row.names = FALSE, quote = FALSE)
write.table(reporteExtenso,        "reporteExtenso.csv",        sep = "\t", row.names = FALSE, quote = FALSE)

