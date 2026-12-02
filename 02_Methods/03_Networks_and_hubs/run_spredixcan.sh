#!/bin/bash
# Run S-PrediXcan in each GTEx tissue.
set -euo pipefail
out=$1
shift
data=01_Data/Integrated_Hubs/MASHR
mkdir -p "$out/TWAS" "$out/Logs"
for tissue in "$@"; do
    name="$out/TWAS/$tissue.csv"
    if [[ ! -s "$name" ]]; then
        spredixcan --model_db_path "$data/mashr_$tissue.db" --covariance "$data/mashr_$tissue.txt.gz" \
            --gwas_file "$out/spredixcan_gwas.tsv" --snp_column panel_variant_id --effect_allele_column effect_allele \
            --non_effect_allele_column non_effect_allele --zscore_column zscore --model_db_snp_key varID \
            --separator $'\t' --keep_non_rsid --throw --output_file "$name" > "$out/Logs/spredixcan_$tissue.log" 2>&1
    fi
done
