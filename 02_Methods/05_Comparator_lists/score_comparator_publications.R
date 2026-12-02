# Relate publication counts to list membership for the comparator lists.
library(data.table)
setDTthreads(1L)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, all(dir.exists(args)))
counts_dir <- args[1L]
out <- args[2L]
analysis_class_a24 <- "exploratory, post hoc"
base <- "03_Results/Step_outputs/02_LDL_loci_and_candidate_genes/Candidate_genes/run_001"

for (expr in parse("02_Methods/06_Sensitivity_analyses/score_lead_selection_sensitivity.R")) {
  if (is.call(expr) && identical(expr[[1L]], as.name("<-")) && is.symbol(expr[[2L]]) &&
      as.character(expr[[2L]]) %in% c("interval", "draw_blocks")) eval(expr)
}
source("02_Methods/04_Coronary_evidence/score_corrected_window_random_sets.R")

publication <- fread(file.path(counts_dir, "publication_counts.tsv"))
network <- publication[original_connected == 1L]
measures <- c(degree = "degree", betweenness = "betweenness", harmonic_closeness = "closeness")
definitions <- c(all_linked = "linked_pmids_all", exclude_broad = "linked_pmids_excluding_broad")
panels <- c("original_hub", "discovery", "original_degree", "TOP52_LOCI", "L2G52",
            "NOTEXT_HUB52", "EXPONLY_HUB52", "original_connected")
stopifnot(nrow(network) == 468L, !anyDuplicated(publication$gene),
          all(publication[, lapply(.SD, sum), .SDcols = panels] == rep(c(52L, 468L), c(7L, 1L))),
          all(is.na(publication$linked_pmids_all) == is.na(publication$linked_pmids_excluding_broad)),
          all(is.na(publication$linked_pmids_all) == (publication$mapping_status != "one_to_one")),
          all(publication$linked_pmids_excluding_broad <= publication$linked_pmids_all, na.rm = TRUE))

correlate <- function(n_pub, measure_values) {
  as.numeric(suppressWarnings(cor(log10(1 + n_pub), measure_values, method = "spearman")))
}

correlations <- rbindlist(lapply(names(definitions), function(definition) {
  field <- definitions[[definition]]
  complete <- network[!is.na(get(field)) & chromosome_status == "unique_autosome"]
  complete[, chromosome := as.integer(chromosome)]
  setorder(complete, chromosome, gene)
  stopifnot(nrow(complete) >= 2L, !anyNA(complete[, c(field, unname(measures)), with = FALSE]))
  weights <- draw_blocks(complete$chromosome)
  block <- match(complete$chromosome, unique(complete$chromosome))
  n_chromosomes <- nrow(weights)
  n_pub <- complete[[field]]
  measure_values <- as.matrix(complete[, unname(measures), with = FALSE])
  point <- correlate(n_pub, measure_values)
  draws <- vapply(seq_len(ncol(weights)), function(i) {
    ids <- rep(seq_len(nrow(complete)), times = weights[block, i])
    correlate(n_pub[ids], measure_values[ids, , drop = FALSE])
  }, numeric(length(measures)))
  intervals <- t(apply(draws, 1L, interval, contributing_chromosomes = n_chromosomes))
  data.table(analysis_class = analysis_class_a24, count_definition = definition, centrality = names(measures),
             connected_genes = nrow(network), mapped_genes = sum(!is.na(network[[field]])),
             contributing_genes = nrow(complete), contributing_chromosomes = n_chromosomes,
             spearman_rho = point, ci_low = intervals[, 1L], ci_high = intervals[, 2L],
             valid_bootstrap_draws = rowSums(is.finite(draws)), requested_draws = 2000L, seed = 43042L)
}))

summary <- rbindlist(lapply(panels, function(panel) {
  selected <- publication[get(panel) == 1L]
  rbindlist(lapply(names(definitions), function(definition) {
    observed <- selected[[definitions[[definition]]]]
    available <- observed[!is.na(observed)]
    bounds <- if (length(available)) quantile(available, c(.25, .5, .75), type = 7L, names = FALSE) else rep(NA_real_, 3L)
    data.table(analysis_class = analysis_class_a24, panel = panel, count_definition = definition,
               genes = nrow(selected), mapped_genes = length(available), unmapped_genes = sum(is.na(observed)),
               median_pmids = bounds[2L], q1_pmids = bounds[1L], q3_pmids = bounds[3L])
  }))
}))

# The original Analysis 09 draw IDs contain the memberships of every reference set.
candidate_ranks <- fread(file.path(base, "candidate_rankings.tsv"))
locus_links <- fread(file.path(base, "locus_gene_assignments.tsv"))
windows <- fread(file.path(base, "locus_windows.tsv"))
noncontrol <- sort(windows[fcoalesce(as.character(control), "") == "" & window_status == "ready", locus])
pool <- random_pools(candidate_ranks, locus_links, noncontrol)
stopifnot(length(noncontrol) == 271L, length(pool$available) == 468L,
          setequal(network$gene, pool$genes[pool$available]))
hubs <- publication[original_hub == 1L, gene]
draw_connection <- gzfile("03_Results/Step_outputs/05_Comparator_lists/Hub_coverage_comparators/run_001/random_set_draws.tsv.gz", "rt")
archive <- as.data.table(read.delim(draw_connection, stringsAsFactors = FALSE))
close(draw_connection)
stopifnot(nrow(archive) == 20000L, setequal(archive$reference, c("uniform", "exact_matched")))

summarise_reference <- function(name) {
  saved <- archive[reference == name][order(draw)]
  gene_ids <- strsplit(saved$gene_ids, ",", fixed = TRUE)
  stopifnot(identical(saved$draw, seq_len(10000L)), all(lengths(gene_ids) == 52L))
  ids <- matrix(match(unlist(gene_ids, use.names = FALSE), pool$genes), nrow = 52L)
  stopifnot(!anyNA(ids), all(ids %in% pool$available), all(apply(ids, 2L, anyDuplicated) == 0L))
  checked <- random_reference(ids, pool, hubs, locus_links, noncontrol, name, "frozen")
  memberships <- matrix(pool$genes[ids], nrow = nrow(ids))
  stopifnot(identical(as.integer(colSums(matrix(memberships %in% hubs, nrow = nrow(ids)))), saved$hub_overlap))
  if (name == "exact_matched") {
    stopifnot(checked$metadata$median_overlap == 36, checked$metadata$forced_anchor_genes == 20L)
  }
  member_rows <- match(as.vector(memberships), publication$gene)
  stopifnot(!anyNA(member_rows))
  per_draw <- data.table(analysis_class = analysis_class_a24, reference = name, draw = saved$draw,
                        genes = nrow(ids), hub_overlap = saved$hub_overlap)
  score <- rbindlist(lapply(names(definitions), function(definition) {
    field <- definitions[[definition]]
    ref_values <- matrix(publication[[field]][member_rows], nrow = nrow(ids))
    mapped <- colSums(!is.na(ref_values))
    per_draw[, mapped_genes := mapped]
    medians <- apply(ref_values, 2L, median, na.rm = TRUE)
    per_draw[, (paste0("median_pmids_", definition)) := medians]
    observed <- summary[panel == "original_hub" & count_definition == definition]
    valid <- sum(is.finite(medians))
    below <- sum(medians < observed$median_pmids, na.rm = TRUE)
    equal <- sum(medians == observed$median_pmids, na.rm = TRUE)
    data.table(analysis_class = analysis_class_a24, count_definition = definition, reference = name,
               hub_median_pmids = observed$median_pmids, hub_mapped_genes = observed$mapped_genes,
               archived_draws = ncol(ids), valid_draws = valid, below = below, equal = equal,
               min_mapped_genes = min(mapped), median_mapped_genes = median(mapped), max_mapped_genes = max(mapped),
               midrank_percentile = if (valid && is.finite(observed$median_pmids)) 100 * (below + .5 * equal) / valid else NA_real_)
  }))
  list(summary = score, per_draw = per_draw)
}
references <- lapply(c("uniform", "exact_matched"), summarise_reference)
result <- list(centrality_publication_correlation = correlations, list_publication_summary = summary,
               publication_random_reference = rbindlist(lapply(references, "[[", "summary")),
               publication_random_draws = rbindlist(lapply(references, "[[", "per_draw")))
stopifnot(nrow(correlations) == 6L, nrow(summary) == 16L, nrow(result$publication_random_reference) == 4L,
          nrow(result$publication_random_draws) == 20000L)
for (name in names(result)) {
  path <- file.path(out, paste0(name, ".tsv"))
  stopifnot(!file.exists(path))
  fwrite(result[[name]], path, sep = "\t", na = "NA")
}
cat("PASS count-panel membership, Spearman bootstrap and both archived random-set references.\n")
