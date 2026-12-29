#!/usr/bin/env bash
# All classifiers on all cohorts, then the scores. Usage: compare.sh RAW DEVELOPMENT FINAL
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd); root=$here/../..; py=${PYTHON:-python}
tenx=$root/data/pbmc10k_v3.h5; model=$root/data/celltypist/data/models/Immune_All_Low.pkl   # both are fetched by notebooks 1 and 2
for d in "$2" "$3"; do
  for f in "$d"/*.h5ad; do
    "$py" "$here/predict_all.py" "$d" "$(basename "$f" .h5ad)" "$1/GSE107011_Processed_data_TPM.txt.gz" "$tenx" "$model"
  done
done
"$py" "$here/development_table.py" "$2"
parts() { (cd "$1" && ls "$2"[0-9].h5ad | sed 's/.h5ad//' | paste -sd,); }
"$py" "$here/score.py" "$3" "$root/results/robust/final_test.json" "$(parts "$3" sepsis):Sepsis" "$(parts "$3" infection):Infections" "$(parts "$3" trisomy8):Trisomy 8:apart"
