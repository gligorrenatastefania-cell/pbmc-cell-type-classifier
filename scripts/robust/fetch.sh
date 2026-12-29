#!/usr/bin/env bash
# Public files for the disease-robust test (about 20 GB). Usage: scripts/robust/fetch.sh RAW_FOLDER
set -euo pipefail
mkdir -p "$1" && cd "$1"
geo=https://ftp.ncbi.nlm.nih.gov/geo/series
get() { mkdir -p "$1"; (cd "$1" && curl -fsSL --retry 5 -C - -O "$2"); }

# development
get GSE164378 $geo/GSE164nnn/GSE164378/suppl/GSE164378_RAW.tar
get GSE164378 $geo/GSE164nnn/GSE164378/suppl/GSE164378_sc.meta.data_3P.csv.gz
tar xf GSE164378/GSE164378_RAW.tar -C GSE164378 --wildcards '*RNA_3P*' '*ADT_3P*'
for f in RNA_counts.tar.gz ADT_counts.tar.gz metadata_per_cell.csv.gz; do get GSE144744 $geo/GSE144nnn/GSE144744/suppl/GSE144744_$f; done
get GSE194315 $geo/GSE194nnn/GSE194315/suppl/GSE194315_PBMC-01-07_processed_data_files.tar.gz
for f in AS_TotalCiteseq_20220711 PSA_TotalCiteseq_20220103; do get GSE194315 $geo/GSE194nnn/GSE194315/suppl/GSE194315_CellMetadata-$f.tsv.gz; done
tar xzf GSE194315/GSE194315_PBMC-01-07_processed_data_files.tar.gz -C GSE194315 --transform 's|.*/||'
get . https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/026/E-MTAB-10026/Files/covid_portal_210320_with_raw.h5ad

# final test
get . $geo/GSE279nnn/GSE279451/suppl/GSE279451_RAW.tar
mkdir -p sep inf t8 && tar xf GSE279451_RAW.tar -C sep
get . $geo/GSE202nnn/GSE202150/suppl/GSE202150_RAW.tar
tar xf GSE202150_RAW.tar -C inf
for f in samples.txt samples_additional.csv; do get . $geo/GSE202nnn/GSE202150/suppl/GSE202150_ADRA03_meta_$f.gz; done
for s in HV-1 HV-2 HV-3 TRIAD-1 TRIAD-2 TRIAD-3 TRIAD-4 TRIAD-7 TRIAD-18; do
  get t8 $geo/GSE272nnn/GSE272583/suppl/GSE272583_${s}_sample_filtered_feature_bc_matrix.h5
done

# references of the compared classifiers
get . $geo/GSE107nnn/GSE107011/suppl/GSE107011_Processed_data_TPM.txt.gz
