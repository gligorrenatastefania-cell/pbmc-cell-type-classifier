#!/usr/bin/env bash
# Public files for the receptor test (about 6 GB). Usage: scripts/receptors/fetch.sh FOLDER
# The locked final test set (GSE354725; GSE334503, GSE333960, GSE333955) is left out on purpose.
set -euo pipefail
mkdir -p "$1"/oesophagus "$1"/myeloma "$1"/rag && cd "$1"
geo=https://ftp.ncbi.nlm.nih.gov/geo/series
get() { curl -fsSL --retry 5 -C - -o "$1" "$2"; }

get oesophagus.tar $geo/GSE244nnn/GSE244746/suppl/GSE244746_RAW.tar
get oesophagus/eso_cells.csv.gz $geo/GSE244nnn/GSE244746/suppl/GSE244746_cell_barcodes.csv.gz
tar xf oesophagus.tar -C oesophagus
for f in oesophagus/*_GEX_*; do ln -sf "$(basename "$f")" "oesophagus/$(basename "$f" | sed -E 's/.*pool-(..)_GEX_/\1./')"; done

get myeloma.tar $geo/GSE234nnn/GSE234261/suppl/GSE234261_RAW.tar
tar xf myeloma.tar -C myeloma
for n in 03 05 07 12 13 15 17 19 22 24; do          # the ten libraries taken at leukapheresis
  for k in barcodes.tsv features.tsv matrix.mtx; do get myeloma/$n.$k.gz $geo/GSE234nnn/GSE234261/suppl/GSE234261_MXMERZ002A_${n}_$k.gz; done
done

for f in CountsH5mat VDJresults demuxletResults; do
  get $f.tar.gz $geo/GSE274nnn/GSE274284/suppl/GSE274284_$f.tar.gz
  tar xzf $f.tar.gz -C rag
done
