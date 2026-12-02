#!/usr/bin/env Rscript
# Summarise the colocalisation results for each gene list.

library(data.table)
setDTthreads(1L)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L, dir.exists(args[1L]), dir.exists(args[3L]))
out <- args[1L]
half_window_bp <- as.integer(args[2L])
stopifnot(half_window_bp %in% c(500000L, 250000L))
fit_dir <- args[3L]

read_run <- function(run, filename) fread(file.path("03_Results/Step_outputs", run, "run_001", filename))
cohorts <- c("PheWeb 411.4", "FinnGen R13")
post <- fread(file.path(fit_dir, "coloc_window_posteriors.tsv"))
matched <- fread(file.path(fit_dir, "variant_matching_qc.tsv"))
key <- c("cohort", "locus", "lead_key")
post_key <- c(key, "prior")
stopifnot(nrow(post) == 1092L, uniqueN(post, by = post_key) == 1092L,
          nrow(matched) == 546L, uniqueN(matched, by = key) == 546L,
          setequal(post$prior, c("primary", "p12_sensitivity")),
          all(post[, .N, by = key]$N == 2L))
check_count <- merge(post[, c(post_key, "matched_variants", "exact_lead_matched"), with = FALSE],
                     matched[, c(key, "matched_variants", "exact_lead_matched"), with = FALSE], by = key)
stopifnot(nrow(check_count) == 1092L,
          all(check_count$matched_variants.x == check_count$matched_variants.y),
          all(check_count$exact_lead_matched.x == check_count$exact_lead_matched.y))
fit_ok <- post$fit_status == "ok"
posteriors <- as.matrix(post[fit_ok, paste0("PP.H", 0:4), with = FALSE])
stopifnot(any(fit_ok), all(is.finite(posteriors) & posteriors >= 0 & posteriors <= 1),
          all(abs(rowSums(posteriors) - 1) <= 1e-8),
          all(post$coloc_positive[fit_ok] == (posteriors[, 5L] >= 0.80)),
          all(post$p1_input == 1e-4 & post$p2_input == 1e-4),
          all(post$p12_input == ifelse(post$prior == "primary", 5e-6, 1e-5)))

a4 <- read_run("04_Coronary_evidence/Lead_direction", "lead_concordance.tsv")
regional <- rbindlist(lapply(seq_along(cohorts), function(i) {
  run <- c("04_Coronary_evidence/UKB_regional_benchmark", "04_Coronary_evidence/FinnGen_regional_benchmark")[i]
  read_run(run, "coronary_locus_status.tsv")[window_status == "ready",
    .(cohort = cohorts[i], locus, lead_key, assessment, minimum_coronary_p, regional_lead_p = coronary_anchor_p)]
}))
stopifnot(nrow(regional) == 546L, uniqueN(regional, by = key) == 546L,
          nrow(a4) == 546L, uniqueN(a4, by = key) == 546L,
          identical(a4[, sum(full_eligible), by = cohort][match(cohorts, cohort)]$V1, c(266L, 262L)),
          all(a4[, sum(shared_eligible), by = cohort]$V1 == 260L))
lead <- merge(a4, regional, by = key)
stopifnot(nrow(lead) == 546L, all(lead$archived_assessment == lead$assessment),
          all(lead[!is.na(coronary_anchor_p), coronary_anchor_p == regional_lead_p]),
          all(lead[full_eligible == 1L,
                   positive_nominal == (coronary_log_or_ldl_raising > 0 & coronary_anchor_p < 0.05)]),
          all(lead[full_eligible == 1L,
                   (assessment == "coronary_positive") == (minimum_coronary_p < 5e-8)]))
lead <- lead[, .(cohort, locus, lead_key, lead_rsid, assessment, full_eligible, shared_eligible,
                 ldl_beta38_alt, ldl_raising_allele, coronary_log_or_ldl_raising, coronary_anchor_se,
                 regional_lead_p, minimum_coronary_p, sign_concordance = as.logical(positive_nominal))]
windows <- merge(post, lead, by = key)
stopifnot(nrow(windows) == 1092L)
windows[, half_window_bp := half_window_bp]
windows[, both_priors_ok := all(fit_status == "ok"), by = key]
shared <- windows[prior == "primary" & shared_eligible == 1L & both_priors_ok, .N, by = locus][N == 2L, locus]
windows[, coloc_full_eligible := full_eligible == 1L & both_priors_ok]
windows[, coloc_shared_eligible := locus %in% shared]
windows[, regional_positive := fcase(assessment == "coronary_positive", TRUE,
                                     assessment == "coronary_no_genomewide_hit", FALSE)]
windows[, lead_p_below_0_05 := regional_lead_p < 0.05]
windows[, concordant_coloc_positive := fifelse(prior == "primary", coloc_positive & sign_concordance, NA)]
windows[, lead_direction := fcase(
  coronary_log_or_ldl_raising < 0, "opposite",
  coronary_log_or_ldl_raising == 0, "zero",
  coronary_log_or_ldl_raising > 0 & lead_p_below_0_05, "expected_p_below_0.05",
  coronary_log_or_ldl_raising > 0 & !lead_p_below_0_05, "expected_p_at_least_0.05",
  default = "unavailable")]
windows[, prior_adjusted := fit_status == "ok" &
          (p1_input != p1_effective | p2_input != p2_effective | p12_input != p12_effective)]
setorder(windows, cohort, locus, prior)
setcolorder(windows, c("analysis_class", "half_window_bp", "cohort", "locus", "chrom38", "control",
                      "lead_rsid", "lead_key", "prior", "assessment"))

disc_dir <- "02_LDL_loci_and_candidate_genes/Candidate_genes"
sens_dir <- "06_Sensitivity_analyses/Nomination_and_ranking"
original_links <- read_run(disc_dir, "locus_gene_assignments.tsv")
expanded_links <- read_run(sens_dir, "gene_locus_assignments.tsv")
top <- read_run("05_Comparator_lists/Top_loci_list", "top52_loci.tsv")
lists <- read_run(sens_dir, "shortlists.tsv")
members <- split(lists$gene, lists$shortlist)
members$discovery <- read_run(disc_dir, "discovery_shortlist.tsv")$gene
members$TOP52_LOCI <- top$gene
methods <- c("original_hub", "discovery", "original_degree", "both_hub", "magma_hub", "spredixcan_hub",
             "expanded_hub", "expanded_degree", "TOP52_LOCI")
stopifnot(setequal(names(members), methods), all(lengths(members) == 52L), uniqueN(top$locus) == 52L,
          all(vapply(members, uniqueN, integer(1)) == 52L),
          length(unique(lapply(members, sort))) == 9L,
          setequal(members$original_hub, read_run(disc_dir, "hub_shortlist.tsv")$gene),
          setequal(members$original_degree, read_run("05_Comparator_lists/Hub_coverage_comparators", "degree_only_shortlist.tsv")$gene))
represented <- setNames(lapply(methods, function(id) {
  if (id == "TOP52_LOCI") return(top$locus)
  links <- if (id %in% c("discovery", "original_hub", "original_degree")) original_links else expanded_links
  stopifnot(all(members[[id]] %in% links$gene))
  links[gene %in% members[[id]], unique(locus)]
}), methods)
joint <- read_run("04_Coronary_evidence/FinnGen_regional_benchmark", "cross_cohort_locus_status.tsv")
stopifnot(identical(joint$locus %in% represented$original_hub, joint$represented_hub),
          identical(joint$locus %in% represented$discovery, joint$represented_baseline))

draw_blocks <- function(chromosome) {
  n <- uniqueN(chromosome)
  if (!n) return(matrix(integer(), nrow = 0L, ncol = 0L))
  set.seed(43042L)
  counts <- replicate(2000L, tabulate(sample.int(n, replace = TRUE), nbins = n))
  matrix(counts, nrow = n)
}
block_total <- function(chromosome, value, draws) {
  if (!length(chromosome)) return(numeric())
  as.vector(crossprod(rowsum(as.numeric(value), chromosome, reorder = FALSE), draws))
}
interval <- function(values, contributing_chromosomes) {
  usable <- values[is.finite(values)]
  if (contributing_chromosomes < 2L || length(usable) < 2L) return(c(NA_real_, NA_real_))
  as.numeric(quantile(usable, c(.025, .975), type = 7L))
}
percentage <- function(numerator, denominator) {
  if (!denominator) return(NA_real_)
  100 * numerator / denominator
}

contrast_specs <- rbind(
  data.table(test = setdiff(methods, "discovery"), reference = "discovery"),
  data.table(test = "original_hub", reference = c("TOP52_LOCI", "original_degree"))
)
specs <- data.table(
  endpoint = c("regional", "sign_concordance", "coloc", "coloc", "concordant_coloc"),
  model_prior = c(NA_character_, NA_character_, "primary", "p12_sensitivity", "primary"),
  field = c("regional_positive", "sign_concordance", "coloc_positive", "coloc_positive", "concordant_coloc_positive"),
  require_fit = c(FALSE, FALSE, TRUE, TRUE, TRUE)
)
coverage <- contrasts <- list()
for (label in cohorts) {
  for (scope in c("all_assessable", "shared_assessable")) {
    scope_flag <- if (scope == "all_assessable") "full_eligible" else "shared_eligible"
    coloc_scope_flag <- if (scope == "all_assessable") "coloc_full_eligible" else "coloc_shared_eligible"
    for (i in seq_len(nrow(specs))) {
      spec <- specs[i]
      use_prior <- if (is.na(spec$model_prior)) "primary" else spec$model_prior
      eligible <- windows[cohort == label & prior == use_prior & get(scope_flag) == 1L][order(locus)]
      source_n <- nrow(eligible)
      if (spec$require_fit) eligible <- eligible[get(coloc_scope_flag)]
      stopifnot(!anyNA(eligible[[spec$field]]), all(!nzchar(eligible$control) | is.na(eligible$control)))
      positive <- eligible[[spec$field]]
      n_positive <- sum(positive)
      draw_eligible <- draw_blocks(eligible$chrom38)
      positive_chromosomes <- eligible$chrom38[positive]
      draw_positive <- draw_blocks(positive_chromosomes)
      denominator <- block_total(positive_chromosomes, rep(1L, n_positive), draw_positive)
      meta <- data.table(analysis_class = "exploratory", half_window_bp, cohort = label, scope,
                         outcome = spec$endpoint, prior = spec$model_prior,
                         assessable_loci = nrow(eligible), excluded_for_fit = source_n - nrow(eligible),
                         positive_loci = n_positive)
      represents <- lapply(represented, function(loci) eligible$locus %in% loci)
      for (id in methods) {
        selected <- represents[[id]]
        selected_positive <- selected & positive
        n_represented <- sum(selected)
        covered <- sum(selected_positive)
        draw_denominator <- block_total(eligible$chrom38, selected, draw_eligible)
        draw_numerator <- block_total(eligible$chrom38, selected_positive, draw_eligible)
        nonzero <- draw_denominator > 0
        yield_chromosomes <- uniqueN(eligible$chrom38[selected])
        bounds <- interval(100 * draw_numerator[nonzero] / draw_denominator[nonzero], yield_chromosomes)
        coverage[[length(coverage) + 1L]] <- cbind(meta, data.table(
          shortlist = id, shortlist_genes = length(members[[id]]),
          represented_assessable_loci = n_represented, represented_positive_loci = covered,
          coverage_percent = percentage(covered, n_positive), positive_yield_percent = percentage(covered, n_represented),
          yield_ci_low_percent = bounds[1L], yield_ci_high_percent = bounds[2L],
          yield_contributing_chromosomes = yield_chromosomes, yield_valid_bootstrap_draws = sum(nonzero)))
      }
      for (j in seq_len(nrow(contrast_specs))) {
        test <- represents[[contrast_specs$test[j]]][positive]
        ref <- represents[[contrast_specs$reference[j]]][positive]
        delta <- as.integer(test) - as.integer(ref)
        n_chrom <- uniqueN(positive_chromosomes)
        bounds <- interval(100 * block_total(positive_chromosomes, delta, draw_positive) / denominator, n_chrom)
        contrasts[[length(contrasts) + 1L]] <- cbind(meta, contrast_specs[j], data.table(
          reference_covered = sum(ref), test_covered = sum(test),
          both = sum(ref & test), test_only = sum(test & !ref), reference_only = sum(ref & !test),
          neither = sum(!ref & !test), difference_pp = percentage(sum(delta), n_positive),
          ci_low_pp = bounds[1L], ci_high_pp = bounds[2L], contributing_chromosomes = n_chrom))
      }
    }
  }
}
coverage <- rbindlist(coverage)
contrasts <- rbindlist(contrasts)
stopifnot(nrow(coverage) == 180L, nrow(contrasts) == 200L,
          all(contrasts$both + contrasts$test_only + contrasts$reference_only + contrasts$neither == contrasts$positive_loci))

audit_columns <- c("analysis_class", "half_window_bp", "cohort", "locus", "lead_rsid", "lead_key", "prior",
                   "PP.H3", "PP.H4", "ldl_raising_allele", "coronary_log_or_ldl_raising",
                   "regional_lead_p", "lead_p_below_0_05", "minimum_coronary_p", "assessment",
                   "full_eligible", "shared_eligible", "coloc_full_eligible", "coloc_shared_eligible")
non_controls <- windows[!nzchar(control) | is.na(control)]
discordant <- non_controls[prior == "primary" & coloc_positive & lead_direction == "opposite", ..audit_columns]
nominations <- unique(rbindlist(lapply(list(original_links, expanded_links, top),
                            function(x) x[, .(locus, gene, symbol)])))
discordant[, nominated_genes := vapply(locus, function(id) {
  genes <- nominations[locus == id][order(symbol, gene)]
  paste(paste0(genes$symbol, " (", genes$gene, ")"), collapse = " | ")
}, character(1))]
discordant[, covering_shortlists := vapply(locus, function(id) {
  paste(methods[vapply(represented, function(loci) id %in% loci, logical(1))], collapse = " | ")
}, character(1))]
outside <- non_controls[coloc_positive & (is.na(regional_positive) | !regional_positive), ..audit_columns]
prior_summary <- windows[, {
  adjusted <- which(prior_adjusted)
  positive <- intersect(adjusted, which(coloc_positive))
  .(fitted_windows = sum(fit_status == "ok"), windows_adjusted = length(adjusted),
    p1_effective_min = if (length(adjusted)) min(p1_effective[adjusted]) else NA_real_,
    p1_effective_max = if (length(adjusted)) max(p1_effective[adjusted]) else NA_real_,
    adjusted_positive_windows = length(positive),
    adjusted_positive_scoring_loci = sum(coloc_full_eligible[positive]),
    adjusted_positive_locus_ids = paste(locus[positive], collapse = " | "))
}, by = .(analysis_class, half_window_bp, cohort, prior)]
agreement <- rbindlist(lapply(c("primary", "p12_sensitivity"), function(model_prior) {
  assessed <- windows[prior == model_prior & coloc_shared_eligible]
  stopifnot(nrow(assessed) == 2L * length(shared), uniqueN(assessed, by = c("cohort", "locus")) == nrow(assessed))
  a <- assessed[cohort == cohorts[1L] & coloc_positive, locus]
  b <- assessed[cohort == cohorts[2L] & coloc_positive, locus]
  n <- length(shared)
  both <- length(intersect(a, b))
  either <- length(union(a, b))
  neither <- n - either
  data.table(analysis_class = "exploratory", half_window_bp, prior = model_prior, shared_assessable_loci = n,
             both_positive = both, pheweb_only = length(setdiff(a, b)), finngen_only = length(setdiff(b, a)),
             neither_positive = neither, overall_agreement_percent = percentage(both + neither, n),
             positive_overlap_percent = percentage(both, either), both_positive_locus_ids = paste(intersect(a, b), collapse = " | "))
}))
controls <- windows[control %in% c("PCSK9", "HMGCR")]
stopifnot(nrow(controls) == 8L, all(controls$full_eligible == 0L & !controls$coloc_shared_eligible))

tables <- list(locus_outcomes = windows, control_loci = controls,
               coverage_by_shortlist = coverage, paired_coverage = contrasts,
               direction_discordant_loci = discordant, prior_adjustment = prior_summary,
               cross_cohort_agreement = agreement, coloc_positive_outside_regional = outside)
for (name in names(tables)) {
  path <- file.path(out, paste0(name, ".tsv"))
  stopifnot(!file.exists(path))
  fwrite(tables[[name]], path, sep = "\t", na = "NA")
}
cat(sprintf("PASS %d bp. %d cohort-window fits at two priors, %d coverage rows, %d paired contrasts, %d direction-discordant rows\n",
            half_window_bp, nrow(windows), nrow(coverage), nrow(contrasts), nrow(discordant)))
