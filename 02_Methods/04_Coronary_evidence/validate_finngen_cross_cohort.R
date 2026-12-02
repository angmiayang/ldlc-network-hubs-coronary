# Independently rebuild the cohort comparisons from the gene assignments and window records.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: validate_finngen_cross_cohort.R ANALYSIS_RUN")
discovery <- "03_Results/Step_outputs/02_LDL_loci_and_candidate_genes/Candidate_genes/run_001"
pheweb <- "03_Results/Step_outputs/04_Coronary_evidence/UKB_regional_benchmark/run_001"
finngen <- args[[1L]]
read_table <- function(folder, name) read.delim(file.path(folder, name), na.strings = c("NA", ""))

loci <- read_table(discovery, "locus_windows.tsv")
loci <- loci[order(loci$locus), ]
assignments <- read_table(discovery, "locus_gene_assignments.tsv")
baseline_genes <- unique(read_table(discovery, "discovery_shortlist.tsv")$gene)
hub_genes <- unique(read_table(discovery, "hub_shortlist.tsv")$gene)
stopifnot(nrow(loci) == 274L, !anyDuplicated(loci$locus), length(baseline_genes) == 52L, length(hub_genes) == 52L)
candidate <- loci$locus %in% assignments$locus
baseline <- loci$locus %in% assignments$locus[assignments$gene %in% baseline_genes]
hub <- loci$locus %in% assignments$locus[assignments$gene %in% hub_genes]
control <- !is.na(loci$control)
ready <- loci$window_status == "ready"

classify <- function(folder) {
  records <- read_table(folder, "coronary_windows.tsv")
  stopifnot(!anyDuplicated(records$locus), setequal(loci$locus, records$locus))
  window <- records[match(loci$locus, records$locus), ]
  lead <- with(window, is.finite(coronary_anchor_p) & coronary_anchor_p >= 0 & coronary_anchor_p <= 1 &
                 is.finite(coronary_anchor_log_or) & is.finite(coronary_anchor_se) & coronary_anchor_se > 0)
  regional <- is.finite(window$minimum_coronary_p) & window$minimum_coronary_p < 5e-8
  stopifnot(all(lead[control]), identical(regional, window$significant_coronary_variants > 0L))
  status <- ifelse(!ready, loci$window_status, ifelse(!lead, "coronary_lead_unavailable",
                    ifelse(regional, "coronary_positive", "coronary_no_genomewide_hit")))
  stopifnot(identical(status, window$coronary_status))
  status[ready & !candidate] <- "no_nominated_gene"
  status[control] <- "reserved_control"
  list(assessable = ready & lead & candidate & !control, regional = regional, status = status)
}

cohorts <- list("PheWeb 411.4" = classify(pheweb), "FinnGen R13" = classify(finngen))
shared <- cohorts[[1L]]$assessable & cohorts[[2L]]$assessable
joint <- read_table(finngen, "cross_cohort_locus_status.tsv")
stopifnot(identical(joint$locus, loci$locus), identical(joint$represented_baseline, baseline),
          identical(joint$represented_hub, hub), identical(joint$candidate_mapped, candidate),
          identical(joint$shared_assessable, shared), identical(joint$pheweb_assessment, cohorts[[1L]]$status),
          identical(joint$finngen_assessment, cohorts[[2L]]$status))

agreement <- read_table(finngen, "shared_regional_concordance.tsv")
stopifnot(nrow(agreement) == 4L, !anyDuplicated(agreement[c("pheweb_regional_hit", "finngen_regional_hit")]))
for (i in seq_len(nrow(agreement))) {
  observed <- shared & cohorts[[1L]]$regional == agreement$pheweb_regional_hit[i] &
    cohorts[[2L]]$regional == agreement$finngen_regional_hit[i]
  stopifnot(sum(observed) == agreement$shared_assessable_loci[i])
}

score <- function(eligible, cohort) {
  positive <- eligible & cohort$regional
  n <- sum(positive)
  b <- baseline[positive]
  h <- hub[positive]
  delta <- as.integer(h) - as.integer(b)
  chrom <- loci$chrom38[positive]
  members <- lapply(unique(chrom), function(block) which(chrom == block))
  block_count <- length(members)
  ci <- c(NA_real_, NA_real_)
  if (block_count >= 2L) {
    set.seed(43042L)
    estimates <- replicate(2000L, {
      blocks <- sample.int(block_count, replace = TRUE)
      rows <- unlist(members[blocks], use.names = FALSE)
      100 * mean(delta[rows])
    })
    stopifnot(all(is.finite(estimates)))
    ci <- quantile(estimates, c(0.025, 0.975), names = FALSE)
  }
  c(genes_per_shortlist = length(hub_genes), all_frozen_loci = nrow(loci),
    assessable_mapped_noncontrol_loci = sum(eligible), coronary_positive_loci = n,
    baseline_represented = sum(b), hub_represented = sum(h), both = sum(b & h),
    baseline_only = sum(b & !h), hub_only = sum(h & !b), neither = sum(!b & !h),
    baseline_percent = if (n) 100 * mean(b) else NA_real_, hub_percent = if (n) 100 * mean(h) else NA_real_,
    difference_pp = if (n) 100 * mean(delta) else NA_real_, ci_low_pp = ci[1L],
    ci_high_pp = ci[2L], contributing_chromosomes = block_count)
}

results <- read_table(finngen, "cohort_coverage.tsv")
stopifnot(nrow(results) == 4L, !anyDuplicated(results[c("cohort", "scope")]))
for (i in seq_len(nrow(results))) {
  cohort <- cohorts[[results$cohort[i]]]
  scope <- results$scope[i]
  stopifnot(!is.null(cohort), scope %in% c("all_assessable", "shared_assessable"))
  eligible <- if (scope == "all_assessable") cohort$assessable else shared
  expected <- score(eligible, cohort)
  actual <- unlist(results[i, names(expected)], use.names = TRUE)
  check <- all.equal(actual, expected, tolerance = 1e-12)
  if (!isTRUE(check)) stop(results$cohort[i], " ", scope, ": ", check)
}
cat(sprintf("PASS: independently reconstructed both shortlist mappings, all 274 locus statuses and %d shared assessable loci.\n", sum(shared)))
cat("PASS: four regional coverage estimates, paired counts, chromosome-block intervals and all four agreement cells reproduced.\n")
