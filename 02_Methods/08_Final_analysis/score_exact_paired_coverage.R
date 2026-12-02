#!/usr/bin/env Rscript
# Compute exact paired comparisons of locus coverage between gene lists.

check <- function(condition, message) {
  if (!isTRUE(condition)) stop(message, call. = FALSE)
  cat("PASS ", message, "\n", sep = "")
}

read_tsv <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
write_tsv <- function(table, path) {
  write.table(table, path, sep = "\t", row.names = FALSE, quote = FALSE)
}

wilson <- function(p, n, z) {
  denominator <- 1 + z^2 / n
  centre <- (p + z^2 / (2 * n)) / denominator
  radius <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / denominator
  c(max(0, centre - radius), min(1, centre + radius))
}

newcombe_10 <- function(both, hub_only, discovery_only, neither) {
  n <- both + hub_only + discovery_only + neither
  hub <- both + hub_only
  discovery <- both + discovery_only
  z <- qnorm(0.975)
  hub_bounds <- wilson(hub / n, n, z)
  discovery_bounds <- wilson(discovery / n, n, z)

  # Newcombe (1998), method 10 corrects only a positive phi numerator.
  numerator <- both * neither - hub_only * discovery_only
  if (numerator > 0) numerator <- max(0, numerator - n / 2)
  denominator <- sqrt(as.double(hub) * (n - hub) * discovery * (n - discovery))
  phi <- if (denominator == 0) 0 else numerator / denominator
  combined_width <- function(x, y) sqrt((x - y)^2 + 2 * (1 - phi) * x * y)
  difference <- (hub_only - discovery_only) / n
  c(
    difference - combined_width(hub / n - hub_bounds[1], discovery_bounds[2] - discovery / n),
    difference + combined_width(hub_bounds[2] - hub / n, discovery / n - discovery_bounds[1])
  )
}

mcnemar_exact <- function(hub_only, discovery_only) {
  m <- hub_only + discovery_only
  if (m == 0) return(1)
  binom.test(hub_only, m, p = 0.5, alternative = "two.sided")$p.value
}

design_sensitivity <- function(n, discordant) {
  q <- discordant / n
  alpha <- 0.05
  target <- 0.80
  possible_m <- 0:n
  reject <- lapply(possible_m, function(m) {
    x <- 0:m
    x[vapply(x, function(k) mcnemar_exact(k, m - k), numeric(1)) <= alpha]
  })
  m_probabilities <- dbinom(possible_m, n, q)
  power_at <- function(difference) {
    if (q == 0) return(0)
    chance_hub_only <- (q + difference) / (2 * q)
    conditional <- vapply(possible_m, function(m) {
      sum(dbinom(reject[[m + 1]], m, chance_hub_only))
    }, numeric(1))
    sum(m_probabilities * conditional)
  }
  maximum <- power_at(q)
  null_rejection <- power_at(0)
  stopifnot(null_rejection <= alpha, abs(maximum - pbinom(5, n, q, lower.tail = FALSE)) < 1e-12)
  minimum <- if (maximum < target) NA_real_ else {
    uniroot(function(difference) power_at(difference) - target, c(0, q), tol = 1e-12)$root
  }
  data.frame(
    discordance_rate = q, exact_alpha = alpha, target_power = target,
    null_rejection_probability = null_rejection, max_absolute_difference_pp = 100 * q,
    max_attainable_power = maximum, min_detectable_absolute_difference_pp = 100 * minimum,
    power_at_minimum = if (is.na(minimum)) NA_real_ else power_at(minimum),
    design_status = if (is.na(minimum)) "unattainable_at_fixed_discordance" else "attainable"
  )
}

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1, dir.exists(args[1]), length(list.files(args[1], pattern = "\\.tsv$")) == 0)
out <- args[1]
thread_vars <- c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "R_DATATABLE_NUM_THREADS")
check(Sys.getenv("CONDA_DEFAULT_ENV") == "ejmhg-ldl" && all(Sys.getenv(thread_vars) == "1"),
      "ejmhg-ldl and single-thread limits verified")
cat("ENV\tR\t", as.character(getRversion()), "\n", sep = "")
cat("ENV\tplatform\t", R.version$platform, "\n", sep = "")
for (pkg in c("base", "stats", "utils")) {
  cat("ENV\t", pkg, "\t", as.character(packageVersion(pkg)), "\n", sep = "")
}

# Published 95% limits in Newcombe (1998), Table III, p. 2641.
examples <- data.frame(
  both = c(20, 36, 35, 1, 54), hub_only = c(12, 12, 14, 97, 0),
  discovery_only = c(2, 2, 0, 1, 0), neither = c(16, 0, 1, 1, 0),
  published_low = c(0.0562, 0.0569, 0.1461, 0.8736, -0.0664),
  published_high = c(0.3292, 0.3404, 0.4175, 0.9850, 0.0664),
  published_method8_low = c(NA, NA, NA, 0.8737, NA),
  published_method8_high = c(NA, NA, NA, 0.9850, NA)
)
calculated <- t(mapply(newcombe_10, examples$both, examples$hub_only,
                      examples$discovery_only, examples$neither))
examples$computed_low <- calculated[, 1]
examples$computed_high <- calculated[, 2]
examples$matches_at_4_decimals <- round(examples$computed_low, 4) == examples$published_low &
  round(examples$computed_high, 4) == examples$published_high
disputed <- !is.na(examples$published_method8_low)
examples$source_qc <- ifelse(disputed, "published_method_8_and_10_disagree", "method_10_check")
check(all(examples$matches_at_4_decimals[!disputed]), "four Newcombe Table III method 10 cases match to four decimals")
# For the discrepant row, the printed rule makes methods 8 and 10 identical because phi is negative.
check(with(examples[disputed, ], both * neither < hub_only * discovery_only && !matches_at_4_decimals &&
             round(computed_low, 4) == published_method8_low && round(computed_high, 4) == published_method8_high),
      "negative-phi case matches the published method 8 bounds per the printed formula")
cat("NOTE Table III (1, 97, 1, 1) prints method 10 lower limit 0.8736 and method 8 lower limit 0.8737\n")
write_tsv(examples, file.path(out, "newcombe_example_check.tsv"))

path03 <- "03_Results/Step_outputs/04_Coronary_evidence/UKB_regional_benchmark/run_001"
path08 <- "03_Results/Step_outputs/04_Coronary_evidence/FinnGen_regional_benchmark/run_001"
pheweb <- read_tsv(file.path(path03, "coronary_locus_status.tsv"))
joint <- read_tsv(file.path(path08, "cross_cohort_locus_status.tsv"))
archive03 <- read_tsv(file.path(path03, "primary_benchmark.tsv"))
archive08 <- read_tsv(file.path(path08, "cohort_coverage.tsv"))
check(nrow(pheweb) == 274 && nrow(joint) == 274 && !anyNA(pheweb$locus) && !anyNA(joint$locus) &&
        !anyDuplicated(pheweb$locus) && !anyDuplicated(joint$locus) && setequal(pheweb$locus, joint$locus),
      "the two accepted locus tables agree on 274 unique IDs")
pheweb <- pheweb[match(joint$locus, pheweb$locus), ]
key_fields <- c("locus", "chrom38", "lead_key", "control", "candidate_mapped",
                "represented_baseline", "represented_hub")
check(all(key_fields %in% names(pheweb)) && all(key_fields %in% names(joint)) &&
        all(vapply(key_fields, function(key) identical(pheweb[[key]], joint[[key]]), logical(1))) &&
        identical(pheweb$assessment, joint$pheweb_assessment),
      "the tables agree on GRCh38 keys, reserved controls, mapping, membership and PheWeb assessments")
flags <- c("candidate_mapped", "represented_baseline", "represented_hub", "shared_assessable")
check(all(vapply(joint[flags], function(x) is.logical(x) && !anyNA(x), logical(1))) &&
        sum(joint$candidate_mapped) == 273 && all(nzchar(joint$lead_key[joint$candidate_mapped])) &&
        !anyDuplicated(joint$lead_key[joint$candidate_mapped]) &&
        identical(setNames(joint$control[nzchar(joint$control)], joint$locus[nzchar(joint$control)])[c("L007", "L076")],
                  c(L007 = "PCSK9", L076 = "HMGCR")) && sum(nzchar(joint$control)) == 2,
      "273 mapped keys and both reserved control identities verified")

eligible <- joint$candidate_mapped & !nzchar(joint$control)
is_assessable <- function(status) eligible & status %in% c("coronary_positive", "coronary_no_genomewide_hit")
status_by_cohort <- list("PheWeb 411.4" = joint$pheweb_assessment, "FinnGen R13" = joint$finngen_assessment)
minimum_p <- list("PheWeb 411.4" = joint$pheweb_minimum_p, "FinnGen R13" = joint$finngen_minimum_p)
assessable <- lapply(status_by_cohort, is_assessable)
check(identical(joint$shared_assessable, Reduce(`&`, assessable)) && sum(joint$shared_assessable) == 260,
      "shared set equals the 260-locus intersection of assessable non-controls")
check(all(is.finite(pheweb$coronary_anchor_p[assessable[["PheWeb 411.4"]]])),
      "all 266 assessable PheWeb loci have a saved exact-lead P value")
for (cohort in names(status_by_cohort)) {
  keep <- assessable[[cohort]]
  p <- minimum_p[[cohort]][keep]
  check(all(is.finite(p) & p >= 0 & p <= 1) &&
          identical(status_by_cohort[[cohort]][keep] == "coronary_positive", p < 5e-8) &&
          all(status_by_cohort[[cohort]][!eligible & nzchar(joint$control)] == "reserved_control"),
        paste(cohort, "regional positive flag agrees with saved minimum P and excludes the two controls"))
}
archive08_pheweb <- archive08[archive08$cohort == "PheWeb 411.4" & archive08$scope == "all_assessable", names(archive03)]
check(isTRUE(all.equal(archive03, archive08_pheweb, tolerance = 0, check.attributes = FALSE)),
      "the two archives agree on the primary PheWeb totals")

paired_rows <- design_rows <- list()
for (cohort in names(status_by_cohort)) {
  for (scope in c("all_assessable", "shared_assessable")) {
    keep <- assessable[[cohort]]
    if (scope == "shared_assessable") keep <- keep & joint$shared_assessable
    positive <- keep & status_by_cohort[[cohort]] == "coronary_positive"
    hub <- joint$represented_hub[positive]
    discovery <- joint$represented_baseline[positive]
    both <- sum(hub & discovery)
    hub_only <- sum(hub & !discovery)
    discovery_only <- sum(!hub & discovery)
    neither <- sum(!hub & !discovery)
    n <- sum(positive)
    difference_pp <- 100 * (hub_only - discovery_only) / n
    summary <- archive08[archive08$cohort == cohort & archive08$scope == scope, ]
    counts <- c(assessable_mapped_noncontrol_loci = sum(keep), coronary_positive_loci = n,
                baseline_represented = sum(discovery), hub_represented = sum(hub), both = both,
                baseline_only = discovery_only, hub_only = hub_only, neither = neither,
                contributing_chromosomes = length(unique(joint$chrom38[positive])))
    check(nrow(summary) == 1 && n > 0 && summary$genes_per_shortlist == 52 &&
            summary$all_frozen_loci == nrow(joint) && all(counts == unlist(summary[names(counts)])) &&
            abs(difference_pp - summary$difference_pp) < 1e-12,
          paste(cohort, scope, "reproduces the archived denominators and paired counts"))
    interval_pp <- 100 * newcombe_10(both, hub_only, discovery_only, neither)
    paired_rows[[length(paired_rows) + 1]] <- data.frame(
      analysis_class = "exploratory", cohort = cohort, scope = scope, assessable_loci = sum(keep),
      coronary_positive_loci = n, both = both, hub_only = hub_only, discovery_only = discovery_only,
      neither = neither, hub_represented = sum(hub), discovery_represented = sum(discovery),
      hub_percent = 100 * mean(hub), discovery_percent = 100 * mean(discovery),
      difference_pp = difference_pp, newcombe10_low_pp = interval_pp[1], newcombe10_high_pp = interval_pp[2],
      mcnemar_exact_two_sided_p = mcnemar_exact(hub_only, discovery_only),
      archived_bootstrap_low_pp = summary$ci_low_pp, archived_bootstrap_high_pp = summary$ci_high_pp
    )
    design_rows[[length(design_rows) + 1]] <- cbind(
      data.frame(analysis_class = "exploratory_design_sensitivity", cohort = cohort, scope = scope,
                 n_pairs = n, n_discordant = hub_only + discovery_only),
      design_sensitivity(n, hub_only + discovery_only)
    )
  }
}
check(identical(which(assessable[["FinnGen R13"]] & joint$finngen_assessment == "coronary_positive"),
                which(joint$shared_assessable & joint$finngen_assessment == "coronary_positive")),
      "the FinnGen full and shared comparisons use the same 35 positive locus IDs")
check(mcnemar_exact(0, 0) == 1 && design_sensitivity(6, 0)$max_attainable_power == 0,
      "zero-discordance exact-test and design branches verified")
write_tsv(do.call(rbind, paired_rows), file.path(out, "paired_coverage.tsv"))
write_tsv(do.call(rbind, design_rows), file.path(out, "design_sensitivity.tsv"))
