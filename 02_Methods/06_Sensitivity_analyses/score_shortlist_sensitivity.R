# Score gene lists of different sizes as a sensitivity analysis.
source("02_Methods/03_Networks_and_hubs/compare_rankings.R")

bootstrap_interval <- function(chromosome, statistic) {
  blocks <- split(seq_along(chromosome), chromosome)
  stopifnot(!anyNA(chromosome), length(blocks) >= 2L)
  set.seed(43042L)
  draws <- lapply(seq_len(2000L), function(i) {
    indices <- unlist(blocks[sample.int(length(blocks), replace = TRUE)], use.names = FALSE)
    statistic(indices)
  })
  draws <- do.call(rbind, draws)
  intervals <- t(apply(draws, 2L, quantile, probs = c(0.025, 0.975), na.rm = TRUE, names = FALSE))
  data.table(ci_low_pp = intervals[, 1L], ci_high_pp = intervals[, 2L],
             contributing_chromosomes = length(blocks), valid_resamples = colSums(is.finite(draws)))
}

lead_probability <- function(p, represented) {
  selected <- sum(represented)
  other <- length(represented) - selected
  if (selected == 0L || other == 0L) return(NA_real_)
  # A smaller reported P has a higher evidence rank. Midranks split ties evenly.
  evidence_rank <- rank(-p, ties.method = "average")
  (sum(evidence_rank[represented]) - selected * (selected + 1) / 2) / (selected * other)
}

plot_coverage <- function(curve, reference_size, path) {
  png(path, width = 1800L, height = 1200L, res = 240L, type = "cairo", bg = "white")
  on.exit(dev.off())
  par(mar = c(4.3, 4.9, 3.2, 1.1), mgp = c(2.6, 0.7, 0), las = 1)
  colors <- c("#0072B2", "#B84400", "#007A5A")
  sizes <- curve$genes_per_shortlist
  plot(sizes, curve$hub_percent, type = "n", xlim = c(1, 100), ylim = c(0, 100),
       xaxs = "i", yaxs = "i", xaxt = "n", yaxt = "n", bty = "l",
       xlab = "Genes per shortlist", ylab = "Eligible loci represented (%)",
       main = "Coronary locus coverage by shortlist size")
  mtext(sprintf("%d LDL-C loci with regional coronary evidence", curve$eligible_loci[1L]),
        side = 3, line = 0.1, cex = 0.78)
  abline(h = seq(0, 100, 25), col = "#E5E7EB")
  abline(v = reference_size, col = "#787878", lty = 3)
  lines(sizes, curve$hub_percent, type = "s", col = colors[1L], lwd = 2.2)
  lines(sizes, curve$discovery_percent, type = "s", col = colors[2L], lty = 2, lwd = 2.2)
  lines(sizes, curve$connected_discovery_percent, type = "s", col = colors[3L], lty = 4, lwd = 2.2)
  axis(1, at = c(1, 25, reference_size, 75, 100))
  axis(2, at = seq(0, 100, 25))
  legend("topleft", inset = 0.024, bty = "n", cex = 0.77, lwd = 2.2,
         legend = c("Network hub ranking", "Discovery ranking", "Discovery ranking among connected genes"),
         col = colors, lty = c(1, 2, 4))
}

score_shortlist_sensitivity <- function(discovery_dir, coronary_dir, output) {
  if (file.exists(output)) stop("Use a new output directory.")
  genes <- fread(file.path(discovery_dir, "candidate_rankings.tsv"))
  edges <- fread(file.path(discovery_dir, "candidate_string_edges.tsv"))
  assignments <- fread(file.path(discovery_dir, "locus_gene_assignments.tsv"), select = c("locus", "gene"))
  original_hubs <- fread(file.path(discovery_dir, "hub_shortlist.tsv"), select = "gene")$gene
  original_discovery <- fread(file.path(discovery_dir, "discovery_shortlist.tsv"), select = "gene")$gene
  stopifnot(!anyNA(genes$gene), !anyDuplicated(genes$gene), !anyNA(assignments),
            !anyDuplicated(assignments), setequal(assignments$gene, genes$gene),
            identical(sort(genes$discovery_rank), seq_len(nrow(genes))))
  discovery_rank <- genes[order(discovery_rank), gene]
  network <- network_ranks(genes$gene, edges)
  centrality <- network$centrality
  sizes <- seq_len(100L)
  stopifnot(nrow(centrality) >= max(sizes), !anyDuplicated(centrality$gene))
  for (measure in c("degree", "betweenness", "closeness")) {
    stopifnot(all(is.finite(centrality[[measure]])))
    positions <- integer(nrow(centrality))
    positions[order(-centrality[[measure]], centrality$gene)] <- seq_len(nrow(centrality))
    set(centrality, j = paste0(measure, "_rank"), value = positions)
  }
  centrality[, worst_rank := pmax(degree_rank, betweenness_rank, closeness_rank)]
  centrality[, rank_sum := degree_rank + betweenness_rank + closeness_rank]
  hub_rank <- centrality[order(worst_rank, rank_sum, gene), gene]
  connected_rank <- discovery_rank[discovery_rank %in% hub_rank]
  reference_size <- length(original_hubs)
  stopifnot(reference_size == 52L, length(original_discovery) == reference_size,
            !anyDuplicated(original_hubs), !anyDuplicated(original_discovery),
            setequal(original_hubs, network$hubs), setequal(original_hubs, head(hub_rank, reference_size)),
            setequal(original_discovery, head(discovery_rank, reference_size)),
            setequal(original_hubs, genes[in_hub == TRUE, gene]),
            setequal(original_discovery, genes[in_baseline == TRUE, gene]))
  cat("PASS: both reconstructed 52-gene lists exactly match the discovery freeze.\n")

  assignments[, `:=`(first_hub_rank = match(gene, hub_rank),
                     first_discovery_rank = match(gene, discovery_rank),
                     first_connected_discovery_rank = match(gene, connected_rank))]
  rank_fields <- c("first_hub_rank", "first_discovery_rank", "first_connected_discovery_rank")
  earliest <- assignments[, lapply(.SD, function(x) min(c(x, Inf), na.rm = TRUE)),
                          by = locus, .SDcols = rank_fields]
  coronary <- fread(file.path(coronary_dir, "coronary_locus_status.tsv"),
                   select = c("locus", "chrom38", "assessment", "coronary_anchor_p",
                              "candidate_mapped", "represented_hub", "represented_baseline"))
  primary <- fread(file.path(coronary_dir, "primary_benchmark.tsv"))
  stopifnot(nrow(primary) == 1L, primary$genes_per_shortlist == reference_size,
            nrow(coronary) == primary$all_frozen_loci, !anyNA(coronary$locus),
            !anyDuplicated(coronary$locus), setequal(earliest$locus, coronary[candidate_mapped == TRUE, locus]))
  loci <- merge(coronary, earliest, by = "locus", all.x = TRUE)
  for (field in rank_fields) {
    set(loci, i = which(!is.finite(loci[[field]])), j = field, value = NA_real_)
  }
  stopifnot(identical(!is.na(loci$first_hub_rank) & loci$first_hub_rank <= reference_size, loci$represented_hub),
            identical(!is.na(loci$first_discovery_rank) & loci$first_discovery_rank <= reference_size,
                      loci$represented_baseline))
  positive <- loci[assessment == "coronary_positive"]
  assessable <- loci[assessment %in% c("coronary_positive", "coronary_no_genomewide_hit")]
  stopifnot(nrow(positive) == primary$coronary_positive_loci, nrow(positive) == 14L,
            nrow(assessable) == primary$assessable_mapped_noncontrol_loci, nrow(assessable) == 266L,
            sum(positive$represented_hub) == primary$hub_represented,
            sum(positive$represented_baseline) == primary$baseline_represented,
            sum(positive$represented_hub & positive$represented_baseline) == primary$both,
            all(assessable$chrom38 %in% seq_len(22L)),
            all(is.finite(assessable$coronary_anchor_p) & assessable$coronary_anchor_p >= 0 &
                assessable$coronary_anchor_p <= 1))
  cat("PASS: all frozen locus memberships, the 14 positive loci, and 266 matched-lead P values reconcile.\n")

  covered <- lapply(positive[, ..rank_fields], function(first_rank) {
    first_rank[is.na(first_rank)] <- Inf
    outer(first_rank, sizes, "<=")
  })
  counts <- lapply(covered, colSums)
  average_coverage <- lapply(covered, function(x) 100 * rowMeans(x))
  curve <- data.table(genes_per_shortlist = sizes, eligible_loci = nrow(positive),
                      hub_represented = counts[[1L]], discovery_represented = counts[[2L]],
                      connected_discovery_represented = counts[[3L]])
  curve[, `:=`(hub_percent = 100 * hub_represented / eligible_loci,
               discovery_percent = 100 * discovery_represented / eligible_loci,
               connected_discovery_percent = 100 * connected_discovery_represented / eligible_loci)]

  coverage_means <- vapply(average_coverage, mean, numeric(1L))
  coverage_differences <- cbind(average_coverage[[1L]] - average_coverage[[2L]],
                                average_coverage[[1L]] - average_coverage[[3L]])
  coverage_summary <- cbind(
    data.table(analysis = "05A", comparison = c("all_discovery_genes", "connected_discovery_genes"),
               estimand = "mean_coverage_across_sizes_1_to_100", eligible_loci = nrow(positive),
               hub_percent = coverage_means[[1L]], discovery_percent = unname(coverage_means[2:3]),
               difference_pp = colMeans(coverage_differences), hub_represented_at_52 = counts[[1L]][reference_size],
               discovery_represented_at_52 = c(counts[[2L]][reference_size], counts[[3L]][reference_size])),
    bootstrap_interval(positive$chrom38, function(i) colMeans(coverage_differences[i, , drop = FALSE]))
  )

  evidence <- function(indices) {
    p <- assessable$coronary_anchor_p[indices]
    c(hub = lead_probability(p, assessable$represented_hub[indices]),
      discovery = lead_probability(p, assessable$represented_baseline[indices]))
  }
  probability <- 100 * evidence(seq_len(nrow(assessable)))
  stopifnot(all(is.finite(probability)))
  lead_summary <- cbind(
    data.table(analysis = "05B", comparison = "frozen_discovery_shortlist",
               estimand = "probability_of_lower_lead_p", eligible_loci = nrow(assessable),
               hub_percent = probability[["hub"]], discovery_percent = probability[["discovery"]],
               difference_pp = probability[["hub"]] - probability[["discovery"]],
               hub_represented_at_52 = sum(assessable$represented_hub),
               discovery_represented_at_52 = sum(assessable$represented_baseline)),
    bootstrap_interval(assessable$chrom38, function(i) {
      compared <- evidence(i)
      100 * (compared[["hub"]] - compared[["discovery"]])
    })
  )
  summary <- rbind(coverage_summary, lead_summary)
  stopifnot(all(summary$valid_resamples > 0L))

  dir.create(output, recursive = TRUE)
  save_table(curve, file.path(output, "coverage_by_size.tsv"))
  save_table(loci, file.path(output, "locus_sensitivity.tsv"))
  save_table(summary, file.path(output, "sensitivity_summary.tsv"))
  plot_coverage(curve, reference_size, file.path(output, "coverage_curve.png"))
  print(summary)
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Usage: score_shortlist_sensitivity.R DISCOVERY_RUN CORONARY_RUN OUTPUT")
score_shortlist_sensitivity(args[[1L]], args[[2L]], args[[3L]])
