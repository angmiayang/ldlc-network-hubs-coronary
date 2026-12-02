#!/bin/bash
# Rebuild Additional file 1 (Excel) and Figures 1 to 6 from the result tables in ../03_Results/03_Result_tables.
# Needs Python 3 (standard library only) and R 4.5 with data.table, ggplot2, igraph, gridExtra and scales.
# Set RSCRIPT to the Rscript to use (default: Rscript on PATH).
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p Output/Merged_tables
python3 -I 01_Supplementary_tables/build_merged_tables.py ../03_Results/03_Result_tables Output/Merged_tables
python3 -I 01_Supplementary_tables/check_merged_tables.py
python3 -I 01_Supplementary_tables/build_additional_file.py . "Output/Additional file 1.xlsx" 01_Supplementary_tables/table_order.tsv
RSCRIPT="${RSCRIPT:-$(command -v Rscript)}" bash 02_Figures/run_all_figures.sh
