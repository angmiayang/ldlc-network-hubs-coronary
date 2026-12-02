# Compute network centralities and the two size-matched random draw sets.
source("02_Methods/03_Networks_and_hubs/compare_rankings.R")
source("02_Methods/04_Coronary_evidence/score_corrected_window_random_sets.R")
stopifnot(as.character(packageVersion("igraph")) == "2.3.4")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, dir.exists(args[[1L]]))
out <- args[[1L]]
links <- fread(file.path(out, "locus_gene_assignments.tsv"))
windows <- fread(file.path(out, "locus_windows.tsv"))
gene_pools <- fread(file.path(out, "network_candidates.tsv"))
edge_pools <- fread(file.path(out, "network_edges.tsv"))
expected <- fread(file.path(out, "network_inputs.tsv"))
measures <- c("degree", "betweenness", "closeness")
statistics <- by_pool <- list()

for (group in expected$pool) {
  candidates <- gene_pools[pool == group]
  edges <- edge_pools[pool == group]
  goal <- expected[pool == group]
  stopifnot(uniqueN(candidates$gene) == goal$eligible_genes,
            nrow(edges) == goal$edges, all(edges$gene_1 < edges$gene_2),
            uniqueN(edges, by = c("gene_1", "gene_2")) == nrow(edges))
  graph <- network_ranks(candidates$gene, edges)
  ranks <- graph$centrality
  stopifnot(nrow(ranks) > 100L, uniqueN(ranks$gene) == nrow(ranks),
            sum(ranks$degree) == 2L * nrow(edges))
  for (measure in measures) {
    ordered <- order(-ranks[[measure]], ranks$gene)
    ranks[ordered, (paste0(measure, "_rank")) := seq_along(ordered)]
  }
  ranks[, worst_rank := pmax(degree_rank, betweenness_rank, closeness_rank)]
  ranks[, rank_sum := degree_rank + betweenness_rank + closeness_rank]
  setorder(ranks, worst_rank, rank_sum, gene)
  ranks[, `:=`(pool = group, symbol = candidates$symbol[match(gene, candidates$gene)],
               centrality_rank = seq_len(.N), in_top100_intersection = gene %in% graph$hubs)]
  stopifnot(!anyNA(ranks$symbol))
  by_pool[[group]] <- ranks
  components <- igraph::components(igraph::graph_from_data_frame(
    edges[, .(gene_1, gene_2)], directed = FALSE))$no
  statistics[[group]] <- cbind(goal, data.table(connected_genes = nrow(ranks), components = components,
                                               top100_intersection = length(graph$hubs)))
}
original <- by_pool[["positional"]]
hubs <- original[in_top100_intersection == TRUE, gene]
n <- length(hubs)
stopifnot(n > 0L, n <= 100L, setequal(original[seq_len(n), gene], hubs))
cat("PASS G3 N genes at the head of the three-centrality order reproduce the full intersection. N =", n, "\n")
cat("FABP1 at L028 in HUBS", any(links[locus == "L028" & symbol == "FABP1", gene] %in% hubs), "\n")

ranks_path <- file.path(out, "network_centrality.tsv")
structure_path <- file.path(out, "network_structure.tsv")
stopifnot(!file.exists(ranks_path), !file.exists(structure_path))
save_table(rbindlist(by_pool), ranks_path)
save_table(rbindlist(statistics), structure_path)

universe <- sort(windows[window_status == "ready" & fcoalesce(control, "") == "", locus])
stopifnot(length(universe) == 271L)
positional <- merge(gene_pools[pool == "positional", .(gene)], original[, .(gene, degree)], by = "gene", all.x = TRUE)
pool <- random_pools(positional, links, universe)
summaries <- list()
for (label in c("uniform", "exact_matched")) {
  indices <- random_draw_indices(pool, hubs, label)
  result <- random_reference(indices, pool, hubs, links, universe, label, "standardised")
  seed <- if (label == "uniform") 43042L else 43043L
  selected <- matrix(pool$genes[indices], nrow = n)
  members <- data.table(reference = label, draw = seq_len(ncol(indices)), seed = seed, genes_per_draw = n,
                        hub_overlap = colSums(matrix(selected %in% hubs, nrow = n)),
                        gene_ids = apply(selected, 2L, paste, collapse = ","))
  path <- file.path(out, paste0("random_", label, ".tsv.gz"))
  stopifnot(!file.exists(path))
  fwrite(members, path, sep = "\t", compress = "gzip")
  summaries[[label]] <- result$metadata
  cat("PASS", label, nrow(members), "draws, seed", seed, "with", n, "distinct genes per draw.\n")
}
save_table(rbindlist(summaries), file.path(out, "random_reference_structure.tsv"))
