#!/bin/bash
# Rebuild Additional file 1 (Excel) and Figures 1 to 6 from the final result tables in 00_Source_A27.
# Needs Python 3 (standard library only) and R 4.5 with data.table, ggplot2, igraph, gridExtra and scales.
# Set RSCRIPT to the Rscript to use (default: Rscript on PATH).
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p 06_Tables 02_Supplementary
python3 -I 03_Scripts/build_merged_tables_v16.py 00_Source_A27 06_Tables
python3 -I 03_Scripts/verify_merged_tables_v16.py
python3 -I 03_Scripts/build_additional_file_v16.py . "02_Supplementary/Additional file 1.xlsx" 04_Checks/table_order.tsv
RSCRIPT="${RSCRIPT:-$(command -v Rscript)}" bash 05_Figures/run_all_figures.sh
