#!/usr/bin/env Rscript
# Fit coloc 5.2.3 single-variant colocalisation for each window.

library(data.table)
stopifnot(as.character(packageVersion("coloc")) == "5.2.3")
setDTthreads(1L)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, all(dir.exists(args)))
out <- args[1L]
matched_dir <- args[2L]
results <- "03_Results/Step_outputs"
cohorts <- c("PheWeb 411.4", "FinnGen R13")
case_fraction <- setNames(c(20454 / 395109, 67091 / 463134), cohorts)
priors <- c(primary = 5e-6, p12_sensitivity = 1e-5)
qc <- fread(file.path(out, "variant_matching_qc.tsv"))
stopifnot(nrow(qc) == 546L, uniqueN(qc, by = c("cohort", "locus")) == 546L)

fit_window <- function(variants, row, prior_name) {
  p12 <- priors[[prior_name]]
  status <- "no_matched_variants"
  posterior <- rep(NA_real_, 5L)
  effective <- rep(NA_real_, 3L)
  warnings <- character()
  if (nrow(variants)) {
    stopifnot(nrow(variants) == row$matched_variants, uniqueN(variants$variant) == nrow(variants),
              all(variants$ldl_n > 0), all(variants$ldl_varbeta > 0), all(variants$coronary_varbeta > 0))
    ldl <- list(snp = variants$variant, beta = variants$ldl_beta, varbeta = variants$ldl_varbeta,
                N = variants$ldl_n, type = "quant", sdY = 1)
    coronary <- list(snp = variants$variant, beta = variants$coronary_beta, varbeta = variants$coronary_varbeta,
                     type = "cc", s = case_fraction[[row$cohort]])
    fit <- tryCatch(withCallingHandlers({
      invisible(capture.output(answer <- coloc::coloc.abf(ldl, coronary, p1 = 1e-4, p2 = 1e-4, p12 = p12)))
      answer
    }, warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = identity)
    status <- "fit_error"
    if (inherits(fit, "error")) {
      warnings <- c(warnings, conditionMessage(fit))
    } else {
      proposed <- unname(fit$summary[paste0("PP.H", 0:4, ".abf")])
      valid <- isTRUE(fit$summary[["nsnps"]] == row$matched_variants) &&
        all(is.finite(proposed) & proposed >= 0 & proposed <= 1) && abs(sum(proposed) - 1) <= 1e-8
      status <- if (valid) "ok" else "invalid_posterior_or_variant_count"
      if (valid) {
        posterior <- proposed
        effective <- unname(fit$priors[c("p1", "p2", "p12")])
      }
    }
  }
  data.table(analysis_class = "exploratory", cohort = row$cohort, locus = row$locus, chrom38 = row$chrom38,
             control = row$control, lead_key = row$lead_key, matched_variants = row$matched_variants,
             exact_lead_matched = row$exact_lead_matched, prior = prior_name,
             p1_input = 1e-4, p2_input = 1e-4, p12_input = p12,
             p1_effective = effective[1L], p2_effective = effective[2L], p12_effective = effective[3L],
             PP.H0 = posterior[1L], PP.H1 = posterior[2L], PP.H2 = posterior[3L], PP.H3 = posterior[4L], PP.H4 = posterior[5L],
             coloc_positive = posterior[5L] >= 0.80, fit_status = status,
             warnings = paste(unique(gsub("[[:space:]]+", " ", warnings)), collapse = " | "))
}

fitted <- vector("list", 1092L)
fit_index <- 0L
for (chrom in sort(unique(qc$chrom38))) {
  data <- fread(file.path(matched_dir, sprintf("chr%02d.tsv", chrom)))
  setkey(data, cohort, locus)
  windows <- qc[chrom38 == chrom]
  stopifnot(nrow(data) == sum(windows$matched_variants))
  for (i in seq_len(nrow(windows))) {
    row <- windows[i]
    variants <- data[list(row$cohort, row$locus), nomatch = 0L]
    for (prior in names(priors)) {
      fit_index <- fit_index + 1L
      fitted[[fit_index]] <- fit_window(variants, row, prior)
    }
  }
}
post <- rbindlist(fitted)
setorder(post, cohort, locus, prior)
stopifnot(nrow(post) == 1092L, uniqueN(post, by = c("cohort", "locus", "prior")) == 1092L,
          any(post$fit_status == "ok"))
fwrite(post, file.path(out, "coloc_window_posteriors.tsv"), sep = "\t", na = "NA")
controls <- post[control %in% c("PCSK9", "HMGCR")]
stopifnot(nrow(controls) == 8L, uniqueN(controls, by = c("cohort", "control", "prior")) == 8L)
fwrite(controls, file.path(out, "control_loci.tsv"), sep = "\t", na = "NA")
cat("PASS 1,092 posterior status rows, including both priors and both controls in each cohort\n")

discovery <- file.path(results, "02_LDL_loci_and_candidate_genes/Candidate_genes/run_001")
sensitivity <- file.path(results, "06_Sensitivity_analyses/Nomination_and_ranking/run_001")
top <- fread(file.path(results, "05_Comparator_lists/Top_loci_list/run_001/top52_loci.tsv"))
original_links <- fread(file.path(discovery, "locus_gene_assignments.tsv"))
expanded_links <- fread(file.path(sensitivity, "gene_locus_assignments.tsv"))
lists <- fread(file.path(sensitivity, "shortlists.tsv"))
members <- split(lists$gene, lists$shortlist)
members$discovery <- fread(file.path(discovery, "discovery_shortlist.tsv"))$gene
members$TOP52_LOCI <- top$gene
methods <- c("original_hub", "discovery", "original_degree", "both_hub", "magma_hub", "spredixcan_hub",
             "expanded_hub", "expanded_degree", "TOP52_LOCI")
stopifnot(setequal(names(members), methods), all(lengths(members) == 52L),
          all(vapply(members, uniqueN, integer(1)) == 52L), uniqueN(top$locus) == 52L,
          setequal(members$original_hub, fread(file.path(discovery, "hub_shortlist.tsv"))$gene),
          setequal(members$original_degree, fread(file.path(results, "05_Comparator_lists/Hub_coverage_comparators/run_001/degree_only_shortlist.tsv"))$gene))
represented <- list()
for (id in methods) {
  links <- if (id %in% c("original_hub", "discovery", "original_degree")) original_links else expanded_links
  if (id != "TOP52_LOCI") stopifnot(all(members[[id]] %in% links$gene))
  represented[[id]] <- if (id == "TOP52_LOCI") top$locus else unique(links[gene %in% members[[id]], locus])
}
joint <- fread(file.path(results, "04_Coronary_evidence/FinnGen_regional_benchmark/run_001/cross_cohort_locus_status.tsv"))
stopifnot(identical(joint$locus %in% represented$original_hub, joint$represented_hub),
          identical(joint$locus %in% represented$discovery, joint$represented_baseline))

a4 <- fread(file.path(results, "04_Coronary_evidence/Lead_direction/run_001/lead_concordance.tsv"))
stopifnot(nrow(a4) == 546L, uniqueN(a4, by = c("cohort", "locus")) == 546L,
          a4[cohort == cohorts[1L], sum(full_eligible)] == 266L,
          a4[cohort == cohorts[2L], sum(full_eligible)] == 262L,
          all(a4[, sum(shared_eligible), by = cohort]$V1 == 260L))
validity <- post[, .(both_priors_ok = all(fit_status == "ok")), by = .(cohort, locus)]
scope <- merge(a4[, .(cohort, locus, full_eligible, shared_eligible, archived_assessment)], validity,
               by = c("cohort", "locus"), all = TRUE)
stopifnot(nrow(scope) == 546L, !anyNA(scope$both_priors_ok), !anyNA(scope$full_eligible))
shared_valid <- scope[shared_eligible == 1L & both_priors_ok, .N, by = locus][N == 2L, locus]

# Preserve the A4 statistic, RNG and positive-locus chromosome order.
paired_interval <- function(chromosome, delta) {
  blocks <- data.table(chromosome, delta)[, .(loci = .N, difference = sum(delta)), by = chromosome]
  if (nrow(blocks) < 2L) return(c(NA_real_, NA_real_))
  set.seed(43042L)
  values <- replicate(2000L, {
    indices <- sample.int(nrow(blocks), replace = TRUE)
    100 * sum(blocks$difference[indices]) / sum(blocks$loci[indices])
  })
  as.numeric(quantile(values, c(.025, .975), type = 7L))
}
percentage <- function(numerator, denominator) {
  if (denominator == 0L) return(NA_real_)
  100 * numerator / denominator
}

coverage <- contrasts <- diagnostics <- list()
for (label in cohorts) {
  full_loci <- scope[cohort == label & full_eligible == 1L & both_priors_ok, locus]
  regionals <- scope[cohort == label & full_eligible == 1L & archived_assessment == "coronary_positive", locus]
  tested <- post[cohort == label & prior == "primary" & locus %in% regionals & fit_status == "ok"]
  negatives <- tested[PP.H4 < 0.80]
  n_distinct <- sum(negatives$PP.H3 > 0.50)
  diagnostics[[label]] <- data.table(
    analysis_class = "exploratory", cohort = label, regional_positive_loci = length(regionals),
    regional_positive_valid_primary = nrow(tested), coloc_negative_regional_positive = nrow(negatives),
    distinct_signal_posterior_gt_half = n_distinct,
    distinct_signal_percent = percentage(n_distinct, nrow(negatives)),
    flag_for_250kb_review = if (nrow(negatives)) 2L * n_distinct > nrow(negatives) else NA)
  groups <- list(all_assessable = full_loci, shared_assessable = intersect(full_loci, shared_valid))
  for (scope_name in names(groups)) {
    eligible <- groups[[scope_name]]
    for (prior_name in names(priors)) {
      positive <- post[cohort == label & prior == prior_name & locus %in% eligible & coloc_positive][order(locus)]
      ref <- positive$locus %in% represented$discovery
      n <- nrow(positive)
      for (id in methods) {
        test <- positive$locus %in% represented[[id]]
        represented_assessable <- sum(eligible %in% represented[[id]])
        represented_positive <- sum(test)
        coverage[[length(coverage) + 1L]] <- data.table(
          analysis_class = "exploratory", cohort = label, scope = scope_name, prior = prior_name, shortlist = id,
          shortlist_genes = length(members[[id]]), assessable_loci = length(eligible), coloc_positive_loci = n,
          represented_assessable_loci = represented_assessable, represented_positive_loci = represented_positive,
          coverage_percent = percentage(represented_positive, n),
          positive_yield_percent = percentage(represented_positive, represented_assessable))
        if (id == "discovery") next
        delta <- as.integer(test) - as.integer(ref)
        interval <- paired_interval(positive$chrom38, delta)
        contrasts[[length(contrasts) + 1L]] <- data.table(
          analysis_class = "exploratory", cohort = label, scope = scope_name, prior = prior_name,
          reference = "discovery", test = id, assessable_loci = length(eligible), coloc_positive_loci = n,
          reference_covered = sum(ref), test_covered = represented_positive,
          both = sum(ref & test), test_only = sum(test & !ref), reference_only = sum(ref & !test), neither = sum(!test & !ref),
          difference_pp = percentage(sum(delta), n), ci_low_pp = interval[1L], ci_high_pp = interval[2L],
          contributing_chromosomes = uniqueN(positive$chrom38))
      }
    }
  }
}
coverage <- rbindlist(coverage)
contrasts <- rbindlist(contrasts)
stopifnot(nrow(coverage) == 72L, nrow(contrasts) == 64L,
          all(contrasts$both + contrasts$test_only + contrasts$reference_only + contrasts$neither == contrasts$coloc_positive_loci))
fwrite(coverage, file.path(out, "coverage_by_shortlist.tsv"), sep = "\t", na = "NA")
fwrite(contrasts, file.path(out, "paired_coverage.tsv"), sep = "\t", na = "NA")
fwrite(rbindlist(diagnostics), file.path(out, "regional_positive_diagnostic.tsv"), sep = "\t", na = "NA")
cat("PASS 9 frozen shortlists, 72 coverage rows and 64 paired contrasts using 2,000 resamples with seed 43042\n")
