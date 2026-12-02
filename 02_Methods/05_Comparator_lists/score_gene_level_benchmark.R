#!/usr/bin/env Rscript
# Score each gene list against the curated gene-level benchmark.

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, all(dir.exists(args)))
frozen <- args[1L]
out <- args[2L]
read_table <- function(name) {
  read.delim(file.path(frozen, name), stringsAsFactors = FALSE, check.names = FALSE)
}
write_table <- function(data, name) {
  path <- file.path(out, name)
  stopifnot(!file.exists(path))
  write.table(data, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

truth <- read_table("truth_set_membership.tsv")
members <- read_table("frozen_shortlist_membership.tsv")
sets <- as.character(unique(truth$truth_set))
methods <- unique(members$shortlist)
stopifnot(length(sets) >= 1L, length(methods) == 9L,
          all(table(members$shortlist) == 52L),
          !anyDuplicated(members[c("shortlist", "gene_id")]),
          !anyDuplicated(truth[c("truth_set", "gene_id")]),
          "discovery" %in% methods)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
recall <- contrasts <- detail <- list()

for (id in sets) {
  genes <- truth[truth$truth_set == id & truth$in_integrated_candidates == 1L, ]
  genes <- genes[order(genes$gene_id), ]
  n <- nrow(genes)
  valid_chromosomes <- all(!is.na(genes$chromosome) & genes$chromosome %in% c(1:22, "X", "Y", "MT"))
  chromosome_groups <- unique(genes$chromosome)
  can_bootstrap <- valid_chromosomes && length(chromosome_groups) >= 2L
  if (can_bootstrap) {
    blocks <- split(seq_len(n), factor(genes$chromosome, levels = chromosome_groups))
    set.seed(43042L)
    draws <- replicate(2000L, sample.int(length(blocks), replace = TRUE))
    block_n <- lengths(blocks)
    draw_n <- colSums(matrix(block_n[draws], nrow = length(blocks)))
  }
  reference <- genes$gene_id %in% members$gene_id[members$shortlist == "discovery"]
  for (method in methods) {
    test <- genes$gene_id %in% members$gene_id[members$shortlist == method]
    p <- if (n > 0L) 100 * mean(test) else NA_real_
    recall[[length(recall) + 1L]] <- data.frame(
      analysis_class = "exploratory", truth_set = id, shortlist = method,
      eligible_truth_genes = n, captured = sum(test), missed = n - sum(test), recall_percent = p
    )
    if (n > 0L) detail[[length(detail) + 1L]] <- data.frame(
      analysis_class = "exploratory", truth_set = id, shortlist = method,
      gene_id = genes$gene_id, symbol = genes$symbol, chromosome = genes$chromosome,
      in_original_candidates = genes$in_original_candidates, evidence_sources = genes$evidence_sources,
      result = ifelse(test, "captured", "missed")
    )
    if (method == "discovery") next
    delta <- as.integer(test) - as.integer(reference)
    bounds <- c(NA_real_, NA_real_)
    if (can_bootstrap) {
      block_delta <- vapply(blocks, function(index) sum(delta[index]), integer(1))
      replicate_delta <- 100 * colSums(matrix(block_delta[draws], nrow = length(blocks))) / draw_n
      bounds <- as.numeric(quantile(replicate_delta, c(0.025, 0.975), type = 7L))
    }
    contrasts[[length(contrasts) + 1L]] <- data.frame(
      analysis_class = "exploratory", truth_set = id, test = method, reference = "discovery",
      eligible_truth_genes = n, test_captured = sum(test), reference_captured = sum(reference),
      captured_by_both = sum(test & reference), test_only = sum(test & !reference),
      discovery_only = sum(!test & reference), missed_by_both = sum(!test & !reference),
      difference_pp = if (n > 0L) 100 * mean(delta) else NA_real_,
      ci_low_pp = bounds[1L], ci_high_pp = bounds[2L],
      contributing_chromosomes = if (valid_chromosomes) length(chromosome_groups) else NA_integer_,
      bootstrap_replicates = if (can_bootstrap) 2000L else 0L
    )
  }
}
recall <- do.call(rbind, recall)
contrasts <- do.call(rbind, contrasts)
if (length(detail)) {
  detail <- do.call(rbind, detail)
} else {
  detail <- data.frame(analysis_class = character(), truth_set = character(), shortlist = character(),
                        gene_id = character(), symbol = character(), chromosome = integer(),
                        in_original_candidates = integer(), evidence_sources = character(), result = character())
}
stopifnot(nrow(recall) == 9L * length(sets), nrow(contrasts) == 8L * length(sets),
          nrow(detail) == sum(recall$eligible_truth_genes),
          all(contrasts$eligible_truth_genes == contrasts$captured_by_both + contrasts$test_only +
                contrasts$discovery_only + contrasts$missed_by_both))
write_table(recall, "recall_by_shortlist.tsv")
write_table(contrasts, "paired_recall.tsv")
write_table(detail, "truth_genes_by_shortlist.tsv")
cat(sprintf("PASS %d recall rows, %d paired contrasts and %d captured or missed gene rows\n",
            nrow(recall), nrow(contrasts), nrow(detail)))
