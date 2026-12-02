# Shared functions for network centrality, gene rankings and list scoring.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)

save_table <- function(x, path) {
  pending <- paste0(path, ".part")
  fwrite(x, pending, sep = "\t", na = "NA")
  stopifnot(file.rename(pending, path))
}

combine_tables <- function(directory, pattern) {
  paths <- sort(list.files(directory, pattern, full.names = TRUE))
  if (!length(paths)) return(data.table())
  rbindlist(lapply(paths, fread, showProgress = FALSE), fill = TRUE, use.names = TRUE)
}

network_ranks <- function(genes, network) {
  if (!nrow(network)) {
    return(list(centrality = data.table(gene = character(), degree = numeric(),
                                       betweenness = numeric(), closeness = numeric()), hubs = character()))
  }
  stopifnot(all(network$combined_score > 400), all(c(network$gene_1, network$gene_2) %in% genes))
  graph <- igraph::graph_from_data_frame(network[, .(gene_1, gene_2)], directed = FALSE)
  centrality <- data.table(gene = igraph::V(graph)$name,
                          degree = igraph::degree(graph),
                          betweenness = 2 * igraph::betweenness(graph, directed = FALSE),
                          closeness = igraph::harmonic_centrality(graph, mode = "all"))
  top <- function(field) {
    ordered <- centrality[order(-centrality[[field]], gene), gene]
    head(ordered, 100L)
  }
  list(centrality = centrality, hubs = Reduce(intersect, lapply(c("degree", "betweenness", "closeness"), top)))
}

make_shortlists <- function(fits, annotations, output) {
  dir.create(output, showWarnings = FALSE, recursive = TRUE)
  if (file.exists(file.path(output, "rank_gate.tsv"))) {
    stop("This run already has a frozen ranking. Use a new run directory for modifications.")
  }
  coding <- fread(file.path(annotations, "coding_evidence.tsv"), showProgress = FALSE)
  eqtl <- combine_tables(fits, "\\.gene_coloc\\.tsv$")
  coding_max <- if (nrow(coding)) coding[, .(max_coding_pip = max(pip)), by = .(locus, gene)] else
    data.table(locus = character(), gene = character(), max_coding_pip = numeric())
  eqtl_max <- if (nrow(eqtl)) eqtl[status == "ok" & is.finite(pp4) & pp4 >= 0.80,
                                  .(max_liver_pp4 = max(pp4)), by = .(locus, gene)] else
    data.table(locus = character(), gene = character(), max_liver_pp4 = numeric())
  locus_gene <- merge(coding_max, eqtl_max, by = c("locus", "gene"), all = TRUE)
  write_empty_gate <- function(reason) {
    gate <- data.table(candidate_genes = 0L, connected_genes = 0L, hub_shortlist_size = 0L,
                       genes_shared_between_lists = 0L, status = reason)
    save_table(gate, file.path(output, "rank_gate.tsv"))
    print(gate)
  }
  if (!nrow(locus_gene)) {
    write_empty_gate("no_supported_locus_gene_assignments")
    return(invisible(NULL))
  }
  locus_gene[is.na(max_coding_pip), max_coding_pip := 0]
  locus_gene[is.na(max_liver_pp4), max_liver_pp4 := 0]
  locus_gene[, evidence_class := 2L * (max_coding_pip > 0) + (max_liver_pp4 > 0)]
  setorder(locus_gene, locus, -evidence_class, -max_coding_pip, -max_liver_pp4, gene)
  genes <- copy(locus_gene)
  setorder(genes, -evidence_class, -max_coding_pip, -max_liver_pp4, gene, locus)
  genes <- genes[!duplicated(gene)]
  genes[, discovery_rank := .I]
  symbols <- fread(file.path(annotations, "gene_symbols.tsv"), showProgress = FALSE)
  genes <- merge(genes, symbols, by = "gene", all.x = TRUE, sort = FALSE)
  setorder(genes, discovery_rank)

  network <- fread(file.path(annotations, "candidate_string_edges.tsv"), showProgress = FALSE)
  ranking <- network_ranks(genes$gene, network)
  centrality <- ranking$centrality
  hub_ids <- ranking$hubs
  genes <- merge(genes, centrality, by = "gene", all.x = TRUE, sort = FALSE)
  setorder(genes, discovery_rank)
  shortlist_size <- length(hub_ids)
  baseline_ids <- head(genes$gene, shortlist_size)
  shared <- length(intersect(baseline_ids, hub_ids))
  genes[, `:=`(in_baseline = gene %in% baseline_ids, in_hub = gene %in% hub_ids)]
  stopifnot(sum(genes$in_baseline) == sum(genes$in_hub))
  gate_status <- if (!shortlist_size) "empty_hub_shortlist" else if (shared == shortlist_size) "identical_shortlists" else "distinct_frozen_shortlists"
  gate <- data.table(candidate_genes = nrow(genes), connected_genes = nrow(centrality),
                     hub_shortlist_size = shortlist_size, genes_shared_between_lists = shared, status = gate_status)
  save_table(locus_gene, file.path(output, "locus_gene_assignments.tsv"))
  save_table(genes, file.path(output, "frozen_rankings.tsv"))
  save_table(gate, file.path(output, "rank_gate.tsv"))
  print(gate)
}

coverage <- function(rankings, coronary, loci, output) {
  dir.create(output, showWarnings = FALSE, recursive = TRUE)
  gate <- fread(file.path(rankings, "rank_gate.tsv"))
  if (!identical(gate$status, "distinct_frozen_shortlists")) stop("The crossover comparison requires distinct equal-sized lists")
  genes <- fread(file.path(rankings, "frozen_rankings.tsv"))
  mapped <- fread(file.path(rankings, "locus_gene_assignments.tsv"))
  all_loci <- fread(loci, showProgress = FALSE)
  pairs <- combine_tables(coronary, "\\.coronary\\.tsv$")
  if (!nrow(pairs)) stop("No coronary fits are available")
  stopifnot(!anyDuplicated(pairs$locus))
  ld_count <- summarise_loci(genes, mapped)
  reserved <- all_loci[, .(locus, control)]
  locus_results <- merge(reserved, pairs, by = "locus", all.x = TRUE)
  locus_results <- merge(locus_results, ld_count, by = "locus", all.x = TRUE)
  if (!"pp4" %in% names(locus_results)) locus_results[, pp4 := NA_real_]
  eligible <- locus_results[(is.na(control) | control == "") & candidate_mapped %in% TRUE &
                              status == "ok" & is.finite(pp4) & pp4 >= 0.80]
  denominator <- nrow(eligible)
  save_table(locus_results, file.path(output, "coronary_locus_status.tsv"))
  result <- coverage_estimate(eligible, gate$hub_shortlist_size)
  save_table(result, file.path(output, "primary_benchmark.tsv"))
  print(result)
  if (!denominator) return(invisible(NULL))
  set.seed(43042L)
  if ("sensitivity_pp4" %in% names(eligible)) {
    strict <- eligible[is.finite(sensitivity_pp4) & sensitivity_pp4 >= 0.80]
    save_table(coverage_estimate(strict, gate$hub_shortlist_size), file.path(output, "prior_sensitivity.tsv"))
  }
  grDevices::pdf(file.path(output, "coronary_coverage_difference.pdf"), width = 7, height = 3)
  limits <- range(c(0, result$delta_pp, result$ci_low_pp, result$ci_high_pp), na.rm = TRUE)
  padding <- max(8, diff(limits) / 5)
  plot(result$delta_pp, 1, xlim = limits + c(-padding, padding), ylim = c(0.5, 1.5),
       xlab = "Difference in coverage, hub minus baseline (percentage points)", ylab = "",
       yaxt = "n", pch = 19, main = "Held-out coronary locus coverage")
  abline(v = 0, lty = 2, col = "grey50")
  if (is.finite(result$ci_low_pp)) segments(result$ci_low_pp, 1, result$ci_high_pp, 1, lwd = 2)
  mtext(sprintf("%d shared LDL-C loci | %d genes per shortlist", denominator, gate$hub_shortlist_size), side = 3, line = 0.5)
  invisible(grDevices::dev.off())
}

summarise_loci <- function(genes, mapped) {
  info <- merge(mapped[, .(locus, gene)], genes[, .(gene, in_baseline, in_hub)], by = "gene")
  info[, .(candidate_mapped = TRUE, represented_baseline = any(in_baseline), represented_hub = any(in_hub)), by = locus]
}

coverage_estimate <- function(eligible, shortlist_size) {
  total <- nrow(eligible)
  baseline <- sum(eligible$represented_baseline)
  hub <- sum(eligible$represented_hub)
  interval <- c(NA_real_, NA_real_)
  if (total >= 2L) {
    set.seed(43042L)
    delta <- as.integer(eligible$represented_hub) - as.integer(eligible$represented_baseline)
    interval <- quantile(replicate(2000L, 100 * mean(sample(delta, total, replace = TRUE))), c(0.025, 0.975))
  }
  data.table(genes_per_shortlist = shortlist_size, evaluated_loci = total,
             covered_baseline = baseline, covered_hub = hub,
             baseline_percent = if (total) 100 * baseline / total else NA_real_,
             hub_percent = if (total) 100 * hub / total else NA_real_,
             delta_pp = if (total) 100 * (hub - baseline) / total else NA_real_,
             ci_low_pp = unname(interval[1]), ci_high_pp = unname(interval[2]))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) == 4L && args[[1]] == "freeze") {
    make_shortlists(args[[2]], args[[3]], args[[4]])
  } else if (length(args) == 5L && args[[1]] == "coverage") {
    coverage(args[[2]], args[[3]], args[[4]], args[[5]])
  } else {
    stop("Usage: compare_rankings.R freeze FITS ANNOTATIONS OUTPUT or coverage RANKINGS CORONARY LOCI OUTPUT")
  }
}
