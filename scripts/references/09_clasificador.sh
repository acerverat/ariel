#!/bin/bash
set -e

# Bundle del clasificador de subtipos de B-ALL (bin/clasificaSubtipo.R)
#
# El bundle se genera a partir del cache de entrenamiento del clasificador
# (directorio data_to_run/ de ClasificadorJoaquin: ref_meta.rds, qn_results.rds,
# limma_derived.rds, rf_models.rds, xgb_results.rds). No se descarga: hay que
# indicar donde esta ese cache con la variable CLASSIFIER_CACHE.
#
# Uso: CLASSIFIER_CACHE=/ruta/a/data_to_run bash 09_clasificador.sh /ruta/referencias
#      [CLASSIFIER_VERSION=sj-20261125]
#
# Se construye dentro de la imagen acerverat/ariel-classifier:1.0 para que el
# bundle quede serializado con las mismas versiones de R/ranger/xgboost que lo
# van a usar en el pipeline (docker/build_classifier.sh).

rutaReferencias="$1"
outdir="$rutaReferencias/GRCh38_no_alt/clasificador"
sentinel="$outdir/VERSION"
image="acerverat/ariel-classifier:1.0"

if [[ -f "$sentinel" ]]; then
    echo "[clasificador] Bundle ya presente ($(head -1 "$sentinel")), omitiendo."
    exit 0
fi

if [[ -z "${CLASSIFIER_CACHE:-}" || ! -f "${CLASSIFIER_CACHE}/rf_models.rds" ]]; then
    echo "[clasificador] AVISO: define CLASSIFIER_CACHE=/ruta/a/data_to_run para generar el bundle."
    echo "[clasificador] Omitiendo; el pipeline correra sin clasificador hasta que exista $outdir."
    exit 0
fi

cache="$(realpath "$CLASSIFIER_CACHE")"
scripts="$(dirname "$(realpath "$0")")/.."
version="${CLASSIFIER_VERSION:-sj-$(date -r "$cache/rf_models.rds" +%Y%m%d)}"

echo "[clasificador] Generando bundle $version desde $cache ..."
mkdir -p "$outdir"
docker run --rm -u "$(id -u):$(id -g)" \
    -v "$cache":/cache:ro \
    -v "$(realpath "$outdir")":/out \
    -v "$(realpath "$scripts")":/scripts:ro \
    "$image" Rscript /scripts/buildClassifierBundle.R /cache /out "$version"

echo "[clasificador] Listo."
