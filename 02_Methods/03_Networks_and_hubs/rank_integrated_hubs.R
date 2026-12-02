# Rank equal-sized hub lists on the original and the expanded network.
source("02_Methods/03_Networks_and_hubs/compare_rankings.R")

rank_hubs <- function(candidates, links) {
  ranks <- network_ranks(candidates, links)$centrality
  for (measure in c("degree", "betweenness", "closeness")) {
    order_rank <- order(-ranks[[measure]], ranks$gene)
    ranks[order_rank, (paste0(measure, "_rank")) := seq_along(order_rank)]
  }
  ranks[, worst_rank := pmax(degree_rank, betweenness_rank, closeness_rank)]
  ranks[, rank_sum := degree_rank + betweenness_rank + closeness_rank]
  setorder(ranks, worst_rank, rank_sum, gene)
  ranks[, hub_rank := .I]
  stopifnot(nrow(ranks) >= 52L, !anyDuplicated(ranks$gene))
  ranks
}

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
out <- args[[1L]]
base <- "03_Results/Step_outputs/02_LDL_loci_and_candidate_genes/Candidate_genes/run_001"
orig <- fread(file.path(base, "candidate_rankings.tsv"))
orig_links <- fread(file.path(base, "candidate_string_edges.tsv"))
orig_hubs <- fread(file.path(base, "hub_shortlist.tsv"))$gene
orig_ranks <- rank_hubs(orig$gene, orig_links)
stopifnot(setequal(orig_hubs, head(orig_ranks$gene, 52L)))
cat("PASS: fixed-size centrality rule recovers the frozen original 52 genes.\n")

if (out != "--original-only") {
  stopifnot(!file.exists(file.path(out, "integrated_freeze.json")))
  eligible <- fread(file.path(out, "integrated_gene_evidence.tsv"))[eligible == 1L]
  graph <- fread(file.path(out, "candidate_string_edges.tsv"))
  candidates <- merge(eligible, rank_hubs(eligible$gene, graph), by = "gene", all.x = TRUE)
  candidates[, connected := !is.na(hub_rank)]
  candidates[, original_hub := gene %in% orig_hubs]
  candidates[, expanded_hub := connected & hub_rank <= 52L]
  setorder(candidates, hub_rank, gene, na.last = TRUE)
  stopifnot(sum(candidates$expanded_hub) == 52L, sum(candidates$original_hub) == 52L)
  save_table(candidates, file.path(out, "expanded_network_ranks.tsv"))
  save_table(candidates[expanded_hub == TRUE], file.path(out, "expanded_hub_shortlist.tsv"))
  print(candidates[, .(eligible = .N, connected = sum(connected),
                      shared = sum(expanded_hub & original_hub),
                      new_candidates_in_hubs = sum(expanded_hub & original_positional == 0L),
                      magma_hubs = sum(expanded_hub & magma_pass == 1L),
                      twas_hubs = sum(expanded_hub & twas_pass == 1L))])
}
