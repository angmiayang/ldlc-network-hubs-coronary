# Compare the hub list with the comparator lists on locus coverage.
source("02_Methods/03_Networks_and_hubs/compare_rankings.R")

bootstrap_difference <- function(positive, hub, degree) {
  blocks <- data.table(chromosome = positive$chrom38, difference = as.integer(hub) - as.integer(degree))
  blocks <- blocks[, .(loci = .N, difference = sum(difference)), by = chromosome]
  stopifnot(nrow(blocks) >= 2L)
  set.seed(43042L)
  resamples <- replicate(2000L, {
    sampled <- sample.int(nrow(blocks), replace = TRUE)
    100 * sum(blocks$difference[sampled]) / sum(blocks$loci[sampled])
  })
  as.numeric(quantile(resamples, c(0.025, 0.975), type = 7L))
}

make_draws <- function(pools, sizes, seed) {
  stopifnot(length(pools) == length(sizes), all(lengths(pools) >= sizes), sum(sizes) == 52L)
  set.seed(seed)
  replicate(10000L, unlist(Map(function(pool, size) {
    pool[sample.int(length(pool), size)]
  }, pools, sizes), use.names = FALSE))
}

plot_references <- function(draws, estimates, path) {
  png(path, width = 2400, height = 1740, res = 300, type = "cairo", bg = "white")
  on.exit(dev.off())
  colors <- c("#0072B2", "#B84400", "#007A5A")
  shapes <- c(19, 17, 15)
  layout(matrix(c(1, 1, 2, 3, 4, 5), ncol = 2L, byrow = TRUE), heights = c(0.35, 1, 1))
  par(mar = c(0, 0, 0, 0))
  plot.new()
  legend("center", legend = c("Frozen hubs", "Degree-only", "Frozen discovery"),
         col = colors, pch = shapes, pt.cex = 1.1, horiz = TRUE, bty = "n", x.intersp = 0.75)
  par(mar = c(4.3, 4.4, 3.3, 0.75), mgp = c(2.55, 0.66, 0), las = 1, cex = 0.9)
  for (i in seq_len(nrow(estimates))) {
    row <- estimates[i]
    counts <- unlist(row[, .(hub_represented, degree_represented, discovery_represented)], use.names = FALSE)
    outcomes <- draws[[if (i == 1L) "pheweb_covered" else "finngen_covered"]]
    x <- seq.int(0, max(counts, outcomes))
    for (model in c("uniform", "exact_matched")) {
      observed <- if (model == "uniform") seq_along(counts) else 1L
      p <- 100 * tabulate(outcomes[draws$reference == model] + 1L, nbins = length(x)) / 10000
      top <- max(p)
      mark_height <- top * (1 + 0.13 * observed)
      main <- if (model == "uniform") "Uniform draws" else "Exact matching"
      plot(x, p, type = "n", ylim = c(0, top * 1.5), xlim = range(x) + c(-0.6, 0.6),
           xaxs = "i", yaxs = "i", xaxt = "n", yaxt = "n", bty = "l", main = main,
           xlab = "Coronary-positive loci represented", ylab = "Random sets (%)")
      mtext(sprintf("%s (%d loci)", row$cohort, row$coronary_positive_loci), side = 3, line = 0.15, cex = 0.77)
      step <- if (max(x) > 10L) 2L else 1L
      axis(1, at = seq.int(0, max(x), by = step))
      ticks <- pretty(c(0, top * 1.5), n = 5L)
      ticks <- ticks[ticks <= top * 1.5]
      axis(2, at = ticks)
      abline(h = ticks, col = "#E5E7EB")
      rect(x - 0.43, 0, x + 0.43, p, col = "#AABBC8", border = NA)
      segments(counts[observed], p[counts[observed] + 1L], counts[observed], mark_height,
               col = colors[observed], lwd = 1, lty = 3)
      points(counts[observed], mark_height, pch = shapes[observed], col = colors[observed], cex = 1.12)
    }
  }
}

main <- function(output) {
  if (file.exists(output)) stop("Use a new output directory.")
  discovery <- "03_Results/Step_outputs/02_LDL_loci_and_candidate_genes/Candidate_genes/run_001"
  assignments <- fread(file.path(discovery, "locus_gene_assignments.tsv"), select = c("locus", "gene"))
  loci <- fread(file.path(discovery, "locus_windows.tsv"), select = c("locus", "chrom38", "control"))
  genes <- fread(file.path(discovery, "candidate_rankings.tsv"), select = c("gene", "symbol", "degree", "in_hub", "in_baseline"))
  setorder(genes, gene)
  stopifnot(nrow(genes) == 574L, nrow(loci) == 274L, !anyNA(genes$gene),
            !anyDuplicated(genes$gene), !anyDuplicated(loci$locus), !anyNA(assignments),
            !anyDuplicated(assignments), setequal(assignments$gene, genes$gene), all(assignments$locus %in% loci$locus))
  controls <- loci[!is.na(control) & control != "", locus]
  stopifnot(setequal(controls, c("L007", "L076")))
  opportunity <- assignments[!locus %in% controls, .(nominated_noncontrol_loci = .N), by = gene]
  genes[, nominated_noncontrol_loci := 0L]
  genes[opportunity, nominated_noncontrol_loci := i.nominated_noncontrol_loci, on = "gene"]
  connected <- which(is.finite(genes$degree) & genes$degree > 0)
  hub <- which(genes$in_hub)
  baseline <- which(genes$in_baseline)
  stopifnot(length(connected) == 468L, length(hub) == 52L, length(baseline) == 52L,
            all(hub %in% connected), setequal(genes$gene[hub], fread(file.path(discovery, "hub_shortlist.tsv"))$gene),
            setequal(genes$gene[baseline], fread(file.path(discovery, "discovery_shortlist.tsv"))$gene))
  degree <- head(connected[order(-genes$degree[connected], genes$gene[connected])], 52L)
  shortlist <- cbind(data.table(degree_rank = seq_along(degree)), genes[degree])
  dir.create(output, recursive = TRUE)
  save_table(shortlist, file.path(output, "degree_only_shortlist.tsv"))
  cat(sprintf("Recorded the degree-only shortlist. %d of 52 genes are shared with the frozen hub list.\n", sum(degree %in% hub)))

  cohort <- fread("03_Results/Step_outputs/04_Coronary_evidence/FinnGen_regional_benchmark/run_001/cross_cohort_locus_status.tsv")
  pheweb <- fread("03_Results/Step_outputs/04_Coronary_evidence/UKB_regional_benchmark/run_001/coronary_locus_status.tsv", select = c("locus", "assessment"))
  stopifnot(!anyDuplicated(cohort$locus), !anyDuplicated(pheweb$locus),
            setequal(loci$locus, cohort$locus), setequal(loci$locus, pheweb$locus),
            identical(cohort$pheweb_assessment[match(pheweb$locus, cohort$locus)], pheweb$assessment))
  positive <- list("PheWeb 411.4" = cohort[pheweb_assessment == "coronary_positive"],
                   "FinnGen R13" = cohort[finngen_assessment == "coronary_positive"])
  stopifnot(identical(unname(vapply(positive, nrow, integer(1L))), c(14L, 35L)),
            all(vapply(positive, function(x) all(x$candidate_mapped & !x$locus %in% controls & x$chrom38 %in% 1:22), logical(1L))))
  target <- unique(unlist(lapply(positive, function(x) x$locus), use.names = FALSE))
  membership <- vapply(positive, function(x) target %in% x$locus, logical(length(target)))
  incidence <- matrix(0L, nrow(genes), length(target))
  target_id <- match(assignments$locus, target)
  in_target <- !is.na(target_id)
  incidence[cbind(match(assignments$gene[in_target], genes$gene), target_id[in_target])] <- 1L
  represents <- function(index) colSums(incidence[index, , drop = FALSE]) > 0L
  hub_hits <- represents(hub)
  baseline_hits <- represents(baseline)
  degree_hits <- represents(degree)
  for (x in positive) {
    at <- match(x$locus, target)
    stopifnot(identical(hub_hits[at], x$represented_hub), identical(baseline_hits[at], x$represented_baseline))
  }
  stopifnot(identical(as.integer(colSums(membership[hub_hits, , drop = FALSE])), c(7L, 10L)))
  cat("PASS: frozen gene memberships and hub coverage of 7/14 PheWeb and 10/35 FinnGen loci reproduced.\n")

  stratum <- paste(genes$degree, genes$nominated_noncontrol_loci, sep = ":")
  required <- table(stratum[hub])
  pools <- split(connected, stratum[connected])[names(required)]
  sizes <- as.integer(required)
  non_hubs <- lengths(pools) - sizes
  fields <- do.call(rbind, strsplit(names(required), ":", fixed = TRUE))
  strata <- data.table(degree = as.integer(fields[, 1L]), nominated_noncontrol_loci = as.integer(fields[, 2L]),
                       available_genes = lengths(pools), hubs_required = sizes, non_hubs_available = non_hubs,
                       forced_hubs = ifelse(non_hubs == 0L, sizes, 0L), minimum_hub_overlap = pmax(0L, sizes - non_hubs))
  setorder(strata, degree, nominated_noncontrol_loci)
  stopifnot(nrow(strata) == 31L, sum(strata$forced_hubs) == 20L, sum(strata$minimum_hub_overlap) == 27L,
            sum(strata$minimum_hub_overlap > 0L) == 20L)
  save_table(strata, file.path(output, "matching_strata.tsv"))

  rng_draws <- list(uniform = make_draws(list(connected), 52L, 43042L),
                    exact_matched = make_draws(pools, sizes, 43043L))
  draws <- rbindlist(lapply(names(rng_draws), function(name) {
    ids <- rng_draws[[name]]
    cover <- apply(ids, 2L, function(index) colSums(membership[represents(index), , drop = FALSE]))
    data.table(reference = name, draw = seq_len(ncol(ids)), pheweb_covered = as.integer(cover[1L, ]),
               finngen_covered = as.integer(cover[2L, ]), hub_overlap = colSums(matrix(ids %in% hub, nrow(ids))),
               gene_ids = apply(ids, 2L, function(index) paste(genes$gene[sort(index)], collapse = ",")))
  }))
  stopifnot(nrow(draws) == 20000L, min(draws[reference == "exact_matched", hub_overlap]) >= 27L)
  draw_file <- file.path(output, "random_set_draws.tsv.gz")
  fwrite(draws, paste0(draw_file, ".part"), sep = "\t", compress = "gzip")
  stopifnot(file.rename(paste0(draw_file, ".part"), draw_file))

  reference_range <- function(draw) as.numeric(quantile(draw, c(0.025, 0.5, 0.975), type = 1L))
  percentile <- function(draw, observed) 100 * (mean(draw < observed) + 0.5 * mean(draw == observed))
  estimates <- rbindlist(lapply(seq_along(positive), function(i) {
    x <- positive[[i]]
    at <- match(x$locus, target)
    h <- hub_hits[at]
    d <- degree_hits[at]
    baseline_count <- sum(baseline_hits[at])
    ci <- bootstrap_difference(x, h, d)
    observed <- c(sum(h), sum(d), baseline_count)
    scores <- draws[[if (i == 1L) "pheweb_covered" else "finngen_covered"]]
    uniform <- scores[draws$reference == "uniform"]
    matched <- scores[draws$reference == "exact_matched"]
    u <- reference_range(uniform)
    m <- reference_range(matched)
    data.table(cohort = names(positive)[i], coronary_positive_loci = nrow(x), genes_per_shortlist = 52L,
               hub_represented = sum(h), degree_represented = sum(d), discovery_represented = baseline_count,
               both_hub_and_degree = sum(h & d), hub_only = sum(h & !d), degree_only = sum(d & !h), neither = sum(!h & !d),
               hub_minus_degree_pp = 100 * (sum(h) - sum(d)) / nrow(x), ci_low_pp = ci[1L], ci_high_pp = ci[2L],
               contributing_chromosomes = uniqueN(x$chrom38), uniform_p025 = u[1L], uniform_median = u[2L], uniform_p975 = u[3L],
               uniform_hub_percentile = percentile(uniform, observed[1L]),
               uniform_degree_percentile = percentile(uniform, observed[2L]),
               uniform_discovery_percentile = percentile(uniform, observed[3L]),
               matched_p025 = m[1L], matched_median = m[2L], matched_p975 = m[3L],
               matched_hub_percentile = percentile(matched, observed[1L]))
  }))
  save_table(estimates, file.path(output, "coverage_comparisons.tsv"))
  plot_references(draws, estimates, file.path(output, "random_set_coverage.png"))
  print(estimates[, .(cohort, coronary_positive_loci, hub_represented, degree_represented, discovery_represented,
                     hub_minus_degree_pp, ci_low_pp, ci_high_pp, uniform_hub_percentile, matched_hub_percentile)])
  print(draws[, .(draws = .N, minimum_hub_overlap = min(hub_overlap), median_hub_overlap = median(hub_overlap),
                 maximum_hub_overlap = max(hub_overlap)), by = reference])
  cat(sprintf("The frozen discovery list contains %d of the 468 connected genes.\n", sum(baseline %in% connected)))
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: score_hub_coverage_comparators.R OUTPUT")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
main(args[[1L]])
