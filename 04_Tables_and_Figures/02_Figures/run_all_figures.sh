#!/usr/bin/env bash
# run_all_figures.sh
# Regenerates Figures 1 to 6 for EJMHG-LDL-01 (revision v16) from
# the verified exports in ../../03_Results/03_Result_tables (read-only), and writes
# figure_data_checks.log and sessionInfo.txt in this folder.
# Usage (from anywhere):  bash run_all_figures.sh
# The R environment is used as is; no packages are installed or updated.

set -euo pipefail
cd "$(dirname "$0")"
export LC_ALL=en_US.UTF-8 LANG=en_US.UTF-8
RSCRIPT="${RSCRIPT:-$HOME/miniforge3/envs/ejmhg-ldl/bin/Rscript}"

rm -f figure_data_checks.log
for s in fig1_workflow.R fig2_network.R fig3_locus_coverage.R \
         fig4_paired_differences.R fig5_publication_centrality.R \
         fig6_evidence_matrix.R; do
  echo "== Running $s"
  "$RSCRIPT" "$s"
done

"$RSCRIPT" -e '
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(igraph)
  library(gridExtra); library(scales); library(grid)
})
src <- normalizePath("../../03_Results/03_Result_tables")
inputs <- file.path(src, c(
  "coloc_diagnostics.csv", "comparator_coverage_contrasts.csv",
  "coverage_yield_contrasts_main.csv", "evidence_loci_coloc_both_cohorts.csv",
  "gtex_expression_expanded_hubs.csv", "hub_genes_coronary_evidence.csv",
  "integrated_candidates_network_ranks.csv", "leads_and_windows.csv",
  "list_membership.csv", "locus_aware_coverage_contrasts.csv",
  "primary_mcnemar.csv", "publication_counts_centrality.csv",
  "random_reference_summary.csv", "regional_evidence_hub_lists.csv",
  "string_edges.csv", "numbers_for_text.tsv"))
sha <- vapply(inputs, function(f) strsplit(system2("shasum", c("-a", "256", shQuote(f)), stdout = TRUE), " ")[[1]][1], "")
rec_file <- "../result_tables_sha256.txt"
rec <- if (file.exists(rec_file)) {
  r <- read.table(rec_file, col.names = c("sha", "file"), stringsAsFactors = FALSE)
  setNames(r$sha, r$file)
} else character()
outs <- list.files(".", pattern = "^Figure_([0-9]+)[.](png|pdf)$")
options(width = 200)
sink("sessionInfo.txt")
cat("Session information for Figures 1 to 6 (EJMHG-LDL-01, revision v16)\n")
cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n")
cat("Rscript:", file.path(R.home("bin"), "Rscript"), "\n")
cat("Working directory:", getwd(), "\n")
cat("Source exports:", src, "(read-only)\n")
cat("Random seeds: 43042 (Figure 2 layout, Figure 5 jitter)\n")
cat("Graphics: png(type = \"cairo\", res = 300) and cairo_pdf; font family Arial via fontconfig\n")
cat("Cairo capability:", capabilities("cairo"), "\n")
fcm <- Sys.which("fc-match")
if (nzchar(fcm)) cat("fc-match Arial:", system2(fcm, "Arial", stdout = TRUE), "\n")
cat("\nInput files (SHA-256; compared with ../result_tables_sha256.txt):\n")
print(data.frame(file = basename(inputs), sha256 = unname(sha),
                 matches_recorded = ifelse(basename(inputs) %in% names(rec),
                                           ifelse(unname(sha) == rec[basename(inputs)], "yes", "NO"),
                                           "not recorded")), row.names = FALSE)
cat("\nOutput figures (MD5; PDF checksums change with the embedded creation date):\n")
print(data.frame(file = outs, md5 = unname(tools::md5sum(outs))), row.names = FALSE)
cat("\n")
print(sessionInfo())
sink()
'

echo "== Check summary"
grep -E '^(==== |Checks:)' figure_data_checks.log | paste - - || true
total=$(grep -cE '^(PASS|FAIL) \|' figure_data_checks.log || true)
fails=$(grep -cE '^FAIL \|' figure_data_checks.log || true)
echo "Total checks: $total, FAIL: $fails"
if [ "$fails" -gt 0 ]; then
  echo "FAIL lines present in figure_data_checks.log:"; grep '^FAIL' figure_data_checks.log
  exit 1
else
  echo "All checks PASS."
fi
grep -q ' NO$' sessionInfo.txt && echo "NOTE: an input export differs from ../result_tables_sha256.txt (see sessionInfo.txt)." || true
