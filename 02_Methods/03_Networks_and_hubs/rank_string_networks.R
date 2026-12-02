# Rank genes by STRING network centrality with the definitions used in the main analysis.
source("02_Methods/03_Networks_and_hubs/compare_rankings.R")
stopifnot(as.character(packageVersion("igraph")) == "2.3.4")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, dir.exists(args[[1L]]))
out <- args[[1L]]
base <- "03_Results/Step_outputs/02_LDL_loci_and_candidate_genes/Candidate_genes/run_001"
original <- fread(file.path(base, "candidate_rankings.tsv"))
assignments <- fread(file.path(base, "locus_gene_assignments.tsv"))
measures <- c("degree", "betweenness", "closeness")

rank_centrality <- function(centrality) {
  for (measure in measures) {
    ordered <- order(-centrality[[measure]], centrality$gene)
    centrality[ordered, (paste0(measure, "_rank")) := seq_along(ordered)]
    centrality[, (paste0(measure, "_tie_size")) := .N, by = measure]
  }
  centrality[, worst_rank := pmax(degree_rank, betweenness_rank, closeness_rank)]
  centrality[, rank_sum := degree_rank + betweenness_rank + closeness_rank]
  setorder(centrality, worst_rank, rank_sum, gene)
  centrality[, hub_rank := seq_len(.N)]
  centrality
}

original_edges <- fread(file.path(base, "candidate_string_edges.tsv"))
original_ranks <- rank_centrality(network_ranks(original$gene, original_edges)$centrality)
stopifnot(setequal(head(original_ranks$gene, 52L), fread(file.path(base, "hub_shortlist.tsv"))$gene))
cat("PASS recovered the frozen original 52 with the existing centrality rank rule.\n")

summaries <- list()
memberships <- list()
for (name in c("NOTEXT_HUB52", "EXPONLY_HUB52")) {
  edges <- fread(file.path(out, paste0(name, "_edges.tsv")))
  stopifnot(all(edges$gene_1 < edges$gene_2),
            !anyDuplicated(edges[, .(gene_1, gene_2)]),
            all(edges$combined_score > 400))
  measured <- network_ranks(original$gene, edges)
  ranks <- rank_centrality(measured$centrality)
  ranks[, symbol := original$symbol[match(gene, original$gene)]]
  stopifnot(!anyNA(ranks$symbol), !anyDuplicated(ranks$gene))
  graph <- igraph::graph_from_data_frame(edges[, .(gene_1, gene_2)], directed = FALSE)
  estimable <- nrow(ranks) > 100L
  ranks[, selected := estimable & hub_rank <= 52L]
  save_table(ranks, file.path(out, paste0(name, "_centrality.tsv")))

  stats <- data.table(
    shortlist = name, network_edges = nrow(edges), connected_genes = nrow(ranks),
    components = igraph::components(graph)$no, top_100_intersection = length(measured$hubs),
    membership_status = if (estimable) "estimable" else "not_estimable",
    selected_genes = sum(ranks$selected),
    selected_degree_ties = NA_integer_, selected_betweenness_ties = NA_integer_,
    selected_harmonic_closeness_ties = NA_integer_, selected_any_centrality_tie = NA_integer_,
    cutoff_worst_rank = NA_integer_, cutoff_rank_sum = NA_integer_,
    cutoff_worst_rank_group = NA_integer_, cutoff_worst_rank_retained = NA_integer_,
    cutoff_worst_rank_tie_places = NA_integer_, cutoff_joint_rank_group = NA_integer_,
    cutoff_joint_rank_retained = NA_integer_, cutoff_ensembl_id_tie_places = NA_integer_
  )
  if (estimable) {
    stopifnot(sum(ranks$selected) == 52L)
    chosen <- ranks[selected == TRUE]
    worst <- chosen$worst_rank[52L]
    summed <- chosen$rank_sum[52L]
    worst_retained <- sum(chosen$worst_rank == worst)
    worst_total <- sum(ranks$worst_rank == worst)
    joint_retained <- sum(chosen$worst_rank == worst & chosen$rank_sum == summed)
    joint_total <- sum(ranks$worst_rank == worst & ranks$rank_sum == summed)
    stats[, c(
      "selected_degree_ties", "selected_betweenness_ties", "selected_harmonic_closeness_ties",
      "selected_any_centrality_tie", "cutoff_worst_rank", "cutoff_rank_sum",
      "cutoff_worst_rank_group", "cutoff_worst_rank_retained", "cutoff_worst_rank_tie_places",
      "cutoff_joint_rank_group", "cutoff_joint_rank_retained", "cutoff_ensembl_id_tie_places"
    ) := list(
      sum(chosen$degree_tie_size > 1L), sum(chosen$betweenness_tie_size > 1L),
      sum(chosen$closeness_tie_size > 1L),
      sum(chosen$degree_tie_size > 1L | chosen$betweenness_tie_size > 1L | chosen$closeness_tie_size > 1L),
      worst, summed, worst_total, worst_retained, if (worst_total > worst_retained) worst_retained else 0L,
      joint_total, joint_retained, if (joint_total > joint_retained) joint_retained else 0L
    )]
  }
  summaries[[name]] <- stats
  memberships[[name]] <- ranks[selected == TRUE, .(shortlist = name, shortlist_rank = hub_rank, gene, symbol)]
}

member <- rbindlist(memberships)
loci <- merge(member, unique(assignments[, .(gene, locus)]), by = "gene", allow.cartesian = TRUE)
stopifnot(setequal(member$gene, loci$gene))
setorder(loci, shortlist, shortlist_rank, locus, gene)
setcolorder(loci, c("shortlist", "shortlist_rank", "gene", "symbol", "locus"))
save_table(member, file.path(out, "string_shortlist_membership.tsv"))
save_table(loci, file.path(out, "string_shortlist_locus_assignments.tsv"))
summary <- rbindlist(summaries)
save_table(summary, file.path(out, "string_network_summary.tsv"))
print(summary)
