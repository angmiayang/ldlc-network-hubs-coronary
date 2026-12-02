# Independently check the list-size sensitivity results.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: validate_shortlist_sensitivity.R CORONARY_RUN SENSITIVITY_RUN")
coronary <- fread(file.path(args[1L], "coronary_locus_status.tsv"))
result <- fread(file.path(args[2L], "locus_sensitivity.tsv"))
curve <- fread(file.path(args[2L], "coverage_by_size.tsv"))
summary <- fread(file.path(args[2L], "sensitivity_summary.tsv"))
original_columns <- c("locus", "chrom38", "assessment", "coronary_anchor_p",
                      "represented_hub", "represented_baseline")
stopifnot(identical(result[order(locus), ..original_columns], coronary[order(locus), ..original_columns]))
stopifnot(identical(summary$analysis, c("05A", "05A", "05B")))
positive <- result[assessment == "coronary_positive"]
anchors <- result[assessment %in% c("coronary_positive", "coronary_no_genomewide_hit")]

check_close <- function(first, second, label) {
  if (!isTRUE(all.equal(first, second, tolerance = 1e-11, check.attributes = FALSE))) stop(label)
}

sizes <- seq_len(100L)
ranks <- as.matrix(positive[, .(first_hub_rank, first_discovery_rank, first_connected_discovery_rank)])
counts <- t(vapply(sizes, function(size) colSums(ranks <= size, na.rm = TRUE), numeric(ncol(ranks))))
check_close(counts, as.matrix(curve[, .(hub_represented, discovery_represented,
                                       connected_discovery_represented)]), "Coverage curve counts differ")
stopifnot(identical(curve$genes_per_shortlist, sizes), all(curve$eligible_loci == nrow(positive)))
check_close(100 * counts / nrow(positive),
            as.matrix(curve[, .(hub_percent, discovery_percent, connected_discovery_percent)]),
            "Coverage curve percentages differ")

# At rank r, a locus is represented for exactly max(101 - r, 0) list sizes.
integrated <- pmax(101 - ranks, 0)
integrated[is.na(integrated)] <- 0
check_close(colMeans(integrated), c(summary$hub_percent[1L], summary$discovery_percent[1:2]),
            "Mean coverage differs")

# Enumerate comparisons directly, with half credit for equal P values.
pair_score <- outer(anchors$coronary_anchor_p, anchors$coronary_anchor_p, "<") +
  0.5 * outer(anchors$coronary_anchor_p, anchors$coronary_anchor_p, "==")
pair_probability <- function(represented, weights) {
  first <- weights[represented]
  second <- weights[!represented]
  sum(pair_score[represented, !represented] * outer(first, second)) / (sum(first) * sum(second))
}
anchor_scores <- function(weights) {
  100 * c(pair_probability(anchors$represented_hub, weights),
          pair_probability(anchors$represented_baseline, weights))
}
check_close(anchor_scores(rep(1, nrow(anchors))), c(summary$hub_percent[3L], summary$discovery_percent[3L]),
            "Direct matched lead P comparisons differ")
check_close(summary$hub_percent - summary$discovery_percent, summary$difference_pp, "Contrasts differ")

# Use block multiplicities in place of copying rows when resampling chromosomes.
weighted_replay <- function(loci, statistic) {
  chromosomes <- sort(unique(loci$chrom38))
  row_blocks <- match(loci$chrom38, chromosomes)
  block_count <- length(chromosomes)
  set.seed(43042L)
  draws <- replicate(2000L, {
    multiplicity <- tabulate(sample.int(block_count, size = block_count, replace = TRUE), nbins = block_count)
    statistic(multiplicity[row_blocks])
  }, simplify = FALSE)
  do.call(rbind, draws)
}
coverage_draws <- weighted_replay(positive, function(weights) {
  mean_coverage <- colSums(weights * integrated) / sum(weights)
  mean_coverage[1L] - mean_coverage[2:3]
})
lead_draws <- weighted_replay(anchors, function(weights) {
  scores <- anchor_scores(weights)
  scores[1L] - scores[2L]
})
draws <- cbind(coverage_draws, lead_draws)
intervals <- t(apply(draws, 2L, quantile, probs = c(0.025, 0.975), na.rm = TRUE))
check_close(intervals, as.matrix(summary[, .(ci_low_pp, ci_high_pp)]), "Bootstrap intervals differ")
stopifnot(all(colSums(is.finite(draws)) == summary$valid_resamples),
          all(summary$eligible_loci == c(nrow(positive), nrow(positive), nrow(anchors))),
          all(summary$contributing_chromosomes == c(rep(uniqueN(positive$chrom38), 2L), uniqueN(anchors$chrom38))))
cat("PASS: all locus records, 100 shortlist sizes, both matched lead probabilities and all three paired bootstrap intervals verified.\n")
cat(sprintf("PASS: %d defined resamples per contrast across %d regional and %d matched lead chromosome blocks.\n",
            nrow(draws), uniqueN(positive$chrom38), uniqueN(anchors$chrom38)))
