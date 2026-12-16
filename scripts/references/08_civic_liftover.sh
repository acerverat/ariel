#!/bin/bash
set -e

# Descarga las tablas de CIViC (variantes y evidencia clinica) y la cadena de
# liftOver hg38 -> hg19 de UCSC. Se usan en el reporte del panel de variantes:
# las coordenadas de CIViC estan en GRCh37, por lo que las variantes se
# convierten a hg19 para reportarlas y para cruzarlas con CIViC.
#
# CIViC se actualiza a diario; para actualizar borrar civic/ y volver a correr.
# La fecha de descarga queda en civic/VERSION.

rutaReferencias="$1"
civicdir="$rutaReferencias/GRCh38_no_alt/civic"
liftdir="$rutaReferencias/GRCh38_no_alt/liftover"
mkdir -p "$civicdir" "$liftdir"

if [[ -f "$civicdir/VERSION" ]]; then
    echo "[civic] CIViC ya presente ($(cat "$civicdir/VERSION")), omitiendo descarga."
else
    echo "[civic] Descargando tablas de CIViC (nightly)..."
    for f in VariantSummaries ClinicalEvidenceSummaries; do
        wget -c "https://civicdb.org/downloads/nightly/nightly-${f}.tsv" \
             -O "$civicdir/${f}.tsv"
    done
    date +%Y-%m-%d > "$civicdir/VERSION"
    echo "[civic] Listo."
fi

if [[ -f "$liftdir/hg38ToHg19.over.chain.gz" ]]; then
    echo "[liftover] Cadena hg38ToHg19 ya presente, omitiendo descarga."
else
    echo "[liftover] Descargando cadena hg38ToHg19 (UCSC)..."
    wget -c "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz" \
         -O "$liftdir/hg38ToHg19.over.chain.gz"
    echo "[liftover] Listo."
fi
