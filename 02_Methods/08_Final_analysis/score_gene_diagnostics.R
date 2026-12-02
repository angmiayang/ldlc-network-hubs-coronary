# Compute the gene-level diagnostics for each gene list.
library(data.table)
setDTthreads(1L)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4L, dir.exists(args[1L]), all(file.exists(args[2:3])), dir.exists(args[4L]))
freeze <- args[1L]
out <- args[4L]
analysis_class_a24 <- "secondary exploratory"

assignment <- function(e) {
  if (is.call(e) && identical(e[[1L]], quote(`<-`)) && is.symbol(e[[2L]])) return(as.character(e[[2L]]))
  ""
}
for (e in parse("02_Methods/06_Sensitivity_analyses/score_lead_selection_sensitivity.R")) {
  if (assignment(e) %in% c("interval", "draw_blocks")) eval(e)
}
stopifnot(exists("interval"), exists("draw_blocks"))
write_result <- function(x, name) {
  path <- file.path(out, paste0(name, ".tsv"))
  stopifnot(!file.exists(path))
  fwrite(x, path, sep = "\t", na = "NA")
}

lists <- fread(file.path(freeze, "lists.tsv"))
members <- lapply(split(lists$gene, lists$shortlist), unique)
positional <- fread(file.path(freeze, "locus_gene_assignments.tsv"))
integrated <- fread(file.path(freeze, "integrated_gene_locus_assignments.tsv"))
truth <- fread(args[2L])[truth_set == "CURATED"]
setorder(truth, chromosome, gene_id)
stopifnot(length(members) == 18L, nrow(truth) == 13L, uniqueN(truth$gene_id) == 13L,
          !anyNA(truth$chromosome), all(truth$chromosome %in% seq_len(22L)))
truth[, `:=`(eligible_positional = gene_id %in% positional$gene,
             eligible_integrated = gene_id %in% integrated$gene)]
truth[, c("in_original_candidates", "in_integrated_candidates") := NULL]
stopifnot(all(!truth$eligible_positional | truth$eligible_integrated))
eligible <- truth[eligible_integrated == TRUE]
captured <- vapply(members, function(genes) eligible$gene_id %in% genes, logical(nrow(eligible)))
counts <- colSums(captured)
weights <- draw_blocks(eligible$chromosome)
denominator <- as.vector(crossprod(rowsum(rep(1, nrow(eligible)), eligible$chromosome, reorder = FALSE), weights))
draws <- sweep(100 * crossprod(rowsum(captured * 1, eligible$chromosome, reorder = FALSE), weights), 2, denominator, "/")
point <- 100 * counts / nrow(eligible)
n_chr <- nrow(weights)
recall <- rbindlist(lapply(names(members), function(id) {
  ci <- interval(draws[id, ], n_chr)
  in_full <- truth$gene_id %in% members[[id]]
  data.table(shortlist = id, list_size = length(members[[id]]), all_curated = nrow(truth),
             eligible_positional = sum(truth$eligible_positional), eligible_integrated = nrow(eligible),
             captured_among_all = sum(in_full), full_benchmark_recall_percent = 100 * mean(in_full),
             captured_eligible = counts[[id]], recall_percent = point[[id]],
             ci_low_percent = ci[1L], ci_high_percent = ci[2L],
             captured_eligible_symbols = paste(eligible$symbol[captured[, id]], collapse = ","),
             missed_eligible_symbols = paste(eligible$symbol[!captured[, id]], collapse = ","),
             contributing_chromosomes = n_chr, valid_bootstrap_draws = sum(is.finite(draws[id, ])))
}))
contrasts <- rbindlist(lapply(setdiff(names(members), "DISCOVERY"), function(id) {
  delta <- draws[id, ] - draws["DISCOVERY", ]
  ci <- interval(delta, n_chr)
  data.table(test = id, reference = "DISCOVERY", eligible_integrated = nrow(eligible),
             test_captured = counts[[id]], reference_captured = counts[["DISCOVERY"]],
             difference_pp = point[[id]] - point[["DISCOVERY"]], ci_low_pp = ci[1L], ci_high_pp = ci[2L],
             contributing_chromosomes = n_chr, valid_bootstrap_draws = sum(is.finite(delta)))
}))
gene_results <- rbindlist(lapply(names(members), function(id) {
  copy(truth)[, `:=`(shortlist = id, captured = gene_id %in% members[[id]])]
}))
top <- lists[shortlist == "TOP_LOCI", .(locus, top_locus_gene = gene, top_locus_symbol = symbol)]
hubs_at_top <- lists[shortlist == "TOP_LOCI_HUBGENE", .(locus, hub_gene = gene, hub_symbol = symbol, top_locus_fallback)]
stopifnot(!anyDuplicated(top$locus), !anyDuplicated(hubs_at_top$locus), setequal(top$locus, hubs_at_top$locus))
changes <- merge(top, hubs_at_top, by = "locus")[top_locus_gene != hub_gene]
changes[, `:=`(top_locus_curated = top_locus_gene %in% truth$gene_id, hub_curated = hub_gene %in% truth$gene_id)]
write_result(truth, "curated_truth_eligibility")
write_result(recall, "curated_recall")
write_result(contrasts, "curated_recall_contrasts")
write_result(gene_results, "curated_gene_results")
write_result(changes, "gene_changes_top_loci_hubgene")

publication <- fread(args[3L])
stopifnot(!anyDuplicated(publication$gene), all(is.na(publication$linked_pmids_all) ==
            is.na(publication$linked_pmids_excluding_broad)),
          all(publication$linked_pmids_excluding_broad <= publication$linked_pmids_all, na.rm = TRUE))
centrality <- fread(file.path(freeze, "network_centrality.tsv"))[pool == "positional",
              .(gene, degree, betweenness, closeness)]
network <- merge(centrality, publication[, .(gene, chromosome, chromosome_status, linked_pmids_all,
                                              linked_pmids_excluding_broad)], all.x = TRUE, by = "gene")
stopifnot(nrow(network) == 469L, !anyDuplicated(network$gene))
measures <- c(degree = "degree", betweenness = "betweenness", harmonic_closeness = "closeness")
definitions <- c(all_linked = "linked_pmids_all", exclude_broad = "linked_pmids_excluding_broad")
for (e in parse("02_Methods/05_Comparator_lists/score_comparator_publications.R")) {
  if (assignment(e) %in% c("correlate", "correlations")) eval(e)
}
stopifnot(nrow(correlations) == 6L)
write_result(correlations, "centrality_publication_correlation")

panels <- c(members, list(all_connected = centrality$gene))
pub_summary <- rbindlist(lapply(names(panels), function(id) {
  set <- panels[[id]]
  n <- match(set, publication$gene)
  rbindlist(lapply(names(definitions), function(definition) {
    values <- publication[[definitions[[definition]]]][n]
    bounds <- as.numeric(quantile(values, c(.25, .5, .75), type = 7L, na.rm = TRUE))
    data.table(shortlist = id, count_definition = definition, genes = length(set),
               in_snapshot = sum(!is.na(n)), mapped_genes = sum(!is.na(values)),
               missing_count = sum(is.na(values)), q1_pmids = bounds[1L],
               median_pmids = bounds[2L], q3_pmids = bounds[3L])
  }))
}))
refs <- lapply(c("uniform", "exact_matched"), function(reference) {
  conn <- gzfile(file.path(freeze, paste0("random_", reference, ".tsv.gz")), "rt")
  draw <- as.data.table(read.delim(conn, stringsAsFactors = FALSE))
  close(conn)
  gene_ids <- strsplit(draw$gene_ids, ",", fixed = TRUE)
  stopifnot(identical(draw$draw, seq_len(10000L)), all(lengths(gene_ids) == length(members$HUBS)))
  ids <- match(unlist(gene_ids, use.names = FALSE), publication$gene)
  rbindlist(lapply(names(definitions), function(definition) {
    values <- matrix(publication[[definitions[[definition]]]][ids], nrow = length(members$HUBS))
    medians <- apply(values, 2L, median, na.rm = TRUE)
    observed <- pub_summary[shortlist == "HUBS" & count_definition == definition]
    available <- colSums(!is.na(values))
    valid <- sum(is.finite(medians))
    below <- sum(medians < observed$median_pmids, na.rm = TRUE)
    equal <- sum(medians == observed$median_pmids, na.rm = TRUE)
    data.table(reference = reference, count_definition = definition, hubs_median_pmids = observed$median_pmids,
               hubs_mapped_genes = observed$mapped_genes, draws = nrow(draw), valid_draws = valid, below = below,
               equal = equal, min_mapped_genes = min(available), median_mapped_genes = median(available),
               max_mapped_genes = max(available), midrank_percentile =
                 if (valid > 0L && is.finite(observed$median_pmids)) 100 * (below + .5 * equal) / valid else NA_real_)
  }))
})
write_result(pub_summary, "list_publication_summary")
write_result(rbindlist(refs), "publication_random_reference")
stopifnot(all(recall$captured_eligible <= recall$captured_among_all),
          identical(recall$captured_among_all, gene_results[, .(n = sum(captured)), by = shortlist]$n))
cat("PASS curated truth membership, paired bootstrap, and publication-count diagnostics.\n")
