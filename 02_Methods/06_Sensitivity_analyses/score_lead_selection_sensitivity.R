#!/usr/bin/env Rscript
# Score the gene lists on lead-variant windows only.

library(data.table)
setDTthreads(1L)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, dir.exists(args[1L]), dir.exists(args[2L]))
inputs <- args[1L]
out <- args[2L]
read_run <- function(folder, file, run = "run_001") fread(file.path("03_Results/Step_outputs", folder, run, file))
discovery <- "02_LDL_loci_and_candidate_genes/Candidate_genes"
a4 <- "04_Coronary_evidence/Lead_direction"
a5 <- "04_Coronary_evidence/Colocalisation"
sensitivity <- "06_Sensitivity_analyses/Nomination_and_ranking"

original_links <- read_run(discovery, "locus_gene_assignments.tsv")
expanded_links <- read_run(sensitivity, "gene_locus_assignments.tsv")
expanded_lists <- read_run(sensitivity, "shortlists.tsv")
top <- read_run("05_Comparator_lists/Top_loci_list", "top52_loci.tsv")
members <- split(expanded_lists$gene, expanded_lists$shortlist)
members$discovery <- read_run(discovery, "discovery_shortlist.tsv")$gene
members$TOP52_LOCI <- top$gene
methods <- c("original_hub", "discovery", "original_degree", "both_hub", "magma_hub", "spredixcan_hub",
             "expanded_hub", "expanded_degree", "TOP52_LOCI")
stopifnot(setequal(names(members), methods), all(lengths(members) == 52L),
          all(vapply(members, uniqueN, integer(1)) == 52L), uniqueN(top$locus) == 52L,
          length(unique(lapply(members, sort))) == 9L,
          setequal(members$original_hub, read_run(discovery, "hub_shortlist.tsv")$gene),
          setequal(members$original_degree,
                   read_run("05_Comparator_lists/Hub_coverage_comparators", "degree_only_shortlist.tsv")$gene))
represented <- setNames(lapply(methods, function(id) {
  if (id == "TOP52_LOCI") return(top$locus)
  links <- if (id %in% c("discovery", "original_hub", "original_degree")) original_links else expanded_links
  stopifnot(all(members[[id]] %in% links$gene))
  unique(links[gene %in% members[[id]], locus])
}), methods)
joint <- read_run("04_Coronary_evidence/FinnGen_regional_benchmark", "cross_cohort_locus_status.tsv")
stopifnot(identical(joint$locus %in% represented$original_hub, joint$represented_hub),
          identical(joint$locus %in% represented$discovery, joint$represented_baseline))
specs <- rbind(
  data.table(test = setdiff(methods, "discovery"), reference = "discovery"),
  data.table(test = "original_hub", reference = c("TOP52_LOCI", "original_degree"))
)

leads <- fread(file.path(inputs, "lead_outcomes.tsv"))
versions <- c("frozen", "corrected")
cohorts <- c("PheWeb 411.4", "FinnGen R13")
scopes <- c(all_assessable = "full_eligible", shared_assessable = "shared_eligible")
stopifnot(nrow(leads) == 1092L, uniqueN(leads, by = c("lead_version", "cohort", "locus")) == 1092L,
          setequal(leads$lead_version, versions), setequal(leads$cohort, cohorts),
          all(leads$positive_bonferroni_266 <= leads$positive_nominal, na.rm = TRUE),
          all(leads$shared_eligible <= leads$full_eligible))
fit_data <- rbindlist(list(
  read_run(a5, "coloc_window_posteriors.tsv")[, half_window_bp := 500000L],
  read_run(a5, "250kb/coloc_window_posteriors.tsv", "run_002")[, half_window_bp := 250000L]
), use.names = TRUE)
stopifnot(nrow(fit_data) == 2184L, uniqueN(fit_data, by = c("cohort", "locus", "half_window_bp", "prior")) == 2184L)
key_cols <- c("cohort", "locus", "half_window_bp", "lead_key")
fit_data[, both_priors_ok := all(fit_status == "ok"), by = key_cols]
fits <- fit_data[prior == "primary", .(cohort, locus, half_window_bp, fit_lead_key = lead_key, both_priors_ok, PP.H4)]
stopifnot(all(fits[both_priors_ok == TRUE, is.finite(PP.H4) & PP.H4 >= 0 & PP.H4 <= 1]))
gates <- merge(leads, fits, by = c("cohort", "locus"), allow.cartesian = TRUE)
stopifnot(nrow(gates) == 2184L, all(gates[lead_version == "frozen", fit_lead_key == lead_key]))
gates[, coloc_full_eligible := full_eligible == 1L & both_priors_ok]
gates[, coloc_shared_eligible := shared_eligible == 1L & all(both_priors_ok),
      by = .(lead_version, half_window_bp, locus)]
gates[, concordant_coloc_positive := fifelse(both_priors_ok, PP.H4 >= 0.80 & positive_nominal == 1L, NA)]
gates[, corrected_lead_inside_fit := fifelse(half_window_bp == 500000L,
                                            inside_archived_500kb, inside_archived_250kb)]
gate_fields <- c("lead_version", "half_window_bp", "cohort", "locus", "control", "fit_lead_key",
                 "lead_key", "corrected_lead_inside_fit", "both_priors_ok", "coloc_full_eligible",
                 "coloc_shared_eligible", "PP.H4", "positive_nominal", "concordant_coloc_positive")
fwrite(gates[, ..gate_fields], file.path(out, "lead_coloc_gate.tsv"), sep = "\t", na = "NA")

interval <- function(values, contributing_chromosomes) {
  values <- values[is.finite(values)]
  if (contributing_chromosomes < 2L || length(values) < 2L) return(c(NA_real_, NA_real_))
  as.numeric(quantile(values, c(.025, .975), type = 7L))
}
draw_blocks <- function(chromosome) {
  n <- uniqueN(chromosome)
  if (!n) return(matrix(integer(), nrow = 0L, ncol = 0L))
  set.seed(43042L)
  matrix(replicate(2000L, tabulate(sample.int(n, replace = TRUE), nbins = n)), nrow = n)
}
block_total <- function(chromosome, value, draws) {
  if (!length(chromosome)) return(numeric())
  as.vector(crossprod(rowsum(as.numeric(value), chromosome, reorder = FALSE), draws))
}
percentage <- function(numerator, denominator) {
  if (!denominator) return(NA_real_)
  100 * numerator / denominator
}

score_coverage <- function(x, positive, meta) {
  stopifnot(!anyNA(positive), all(x$control == "" | is.na(x$control)))
  by_set <- lapply(represented, function(ids) x$locus %in% ids)
  n <- sum(positive)
  chroms <- x$chrom38
  positive_chr <- chroms[positive]
  draw_all <- draw_blocks(chroms)
  draw_positive <- draw_blocks(positive_chr)
  positive_denominator <- block_total(positive_chr, rep(1L, n), draw_positive)
  coverage <- rbindlist(lapply(methods, function(id) {
    selected <- by_set[[id]]
    covered <- sum(selected & positive)
    n_selected <- sum(selected)
    denominator <- block_total(chroms, selected, draw_all)
    numerator <- block_total(chroms, selected & positive, draw_all)
    draws <- numerator[denominator > 0] / denominator[denominator > 0]
    bounds <- interval(100 * draws, uniqueN(chroms[selected]))
    cbind(meta, data.table(shortlist = id, assessable_loci = nrow(x), positive_loci = n,
                           represented_assessable_loci = n_selected, represented_positive_loci = covered,
                           coverage_percent = percentage(covered, n), positive_yield_percent = percentage(covered, n_selected),
                           yield_ci_low_percent = bounds[1L], yield_ci_high_percent = bounds[2L],
                           yield_valid_bootstrap_draws = length(draws)))
  }))
  paired <- rbindlist(lapply(seq_len(nrow(specs)), function(i) {
    spec <- specs[i]
    ref <- by_set[[spec$reference]][positive]
    test <- by_set[[spec$test]][positive]
    delta <- as.integer(test) - as.integer(ref)
    draws <- 100 * block_total(positive_chr, delta, draw_positive) / positive_denominator
    bounds <- interval(draws, uniqueN(positive_chr))
    cbind(meta, spec, data.table(assessable_loci = nrow(x), positive_loci = n,
                                test_covered = sum(test), reference_covered = sum(ref),
                                both = sum(test & ref), test_only = sum(test & !ref),
                                reference_only = sum(!test & ref), neither = sum(!test & !ref),
                                difference_pp = percentage(sum(delta), n), ci_low_pp = bounds[1L],
                                ci_high_pp = bounds[2L], contributing_chromosomes = uniqueN(positive_chr),
                                valid_bootstrap_draws = sum(is.finite(draws))))
  }))
  list(coverage = coverage, paired = paired)
}

# The analysis 05B estimand gives half credit to identical P values.
lead_probability <- function(p, selected) {
  n <- sum(selected)
  other <- length(p) - n
  if (n == 0L || other == 0L) return(NA_real_)
  ranks <- rank(-p, ties.method = "average")
  (sum(ranks[selected]) - n * (n + 1) / 2) / (n * other)
}
score_index <- function(x, meta) {
  p <- x$coronary_anchor_p
  stopifnot(all(is.finite(p) & p >= 0 & p <= 1))
  by_set <- lapply(represented, function(ids) x$locus %in% ids)
  score <- function(indices) {
    100 * vapply(by_set, function(selected) lead_probability(p[indices], selected[indices]), numeric(1L))
  }
  point <- score(seq_len(nrow(x)))
  groups <- split(seq_len(nrow(x)), x$chrom38)
  set.seed(43042L)
  draws <- replicate(2000L, score(unlist(groups[sample.int(length(groups), replace = TRUE)], use.names = FALSE)))
  rows <- rbindlist(lapply(methods, function(id) {
    values <- draws[id, ]
    bounds <- interval(values, length(groups))
    cbind(meta, data.table(shortlist = id, assessable_loci = nrow(x), represented = sum(by_set[[id]]),
                           unrepresented = sum(!by_set[[id]]), matched_lead_p_index_percent = point[[id]],
                           ci_low_percent = bounds[1L], ci_high_percent = bounds[2L],
                           contributing_chromosomes = length(groups), valid_bootstrap_draws = sum(is.finite(values))))
  }))
  paired <- rbindlist(lapply(seq_len(nrow(specs)), function(i) {
    spec <- specs[i]
    values <- draws[spec$test, ] - draws[spec$reference, ]
    bounds <- interval(values, length(groups))
    cbind(meta, spec, data.table(assessable_loci = nrow(x), test_percent = point[[spec$test]],
                                reference_percent = point[[spec$reference]],
                                difference_pp = point[[spec$test]] - point[[spec$reference]],
                                ci_low_pp = bounds[1L], ci_high_pp = bounds[2L],
                                contributing_chromosomes = length(groups), valid_bootstrap_draws = sum(is.finite(values))))
  }))
  list(index = rows, paired = paired)
}

scores <- indices <- list()
for (version in versions) {
  for (label in cohorts) {
    for (scope in names(scopes)) {
      meta <- data.table(analysis_class = "exploratory", lead_version = version, cohort = label, scope = scope)
      eligible <- leads[lead_version == version & cohort == label & get(scopes[[scope]]) == 1L][order(locus)]
      for (threshold in c("nominal", "bonferroni_266")) {
        positive <- eligible[[paste0("positive_", threshold)]] == 1L
        scores[[length(scores) + 1L]] <- score_coverage(eligible, positive,
          cbind(meta, data.table(outcome = "sign_concordance", threshold = threshold, half_window_bp = NA_integer_)))
      }
      indices[[length(indices) + 1L]] <- score_index(eligible, meta)
      fit_scope <- if (scope == "all_assessable") "coloc_full_eligible" else "coloc_shared_eligible"
      for (width in c(500000L, 250000L)) {
        evaluable <- gates[lead_version == version & cohort == label & half_window_bp == width &
                           get(fit_scope)][order(locus)]
        scores[[length(scores) + 1L]] <- score_coverage(evaluable, evaluable$concordant_coloc_positive,
          cbind(meta, data.table(outcome = "concordant_coloc", threshold = "primary_nominal", half_window_bp = width)))
      }
    }
  }
}
cover <- rbindlist(lapply(scores, "[[", "coverage"))
paired <- rbindlist(lapply(scores, "[[", "paired"))
index <- rbindlist(lapply(indices, "[[", "index"))
index_paired <- rbindlist(lapply(indices, "[[", "paired"))
stopifnot(nrow(cover) == 288L, nrow(paired) == 320L, nrow(index) == 72L, nrow(index_paired) == 80L,
          all(paired$both + paired$test_only + paired$reference_only + paired$neither == paired$positive_loci))

compare <- function(got, saved, keys, fields) {
  a <- as.data.frame(got[, c(keys, fields), with = FALSE])
  b <- as.data.frame(saved[, c(keys, fields), with = FALSE])
  a <- a[do.call(order, a[keys]), ]
  b <- b[do.call(order, b[keys]), ]
  stopifnot(nrow(a) == nrow(b), !anyDuplicated(a[keys]), !anyDuplicated(b[keys]),
            isTRUE(all.equal(a, b, tolerance = 1e-11, check.attributes = FALSE)))
}
coverage_fields <- c("assessable_loci", "positive_loci", "represented_assessable_loci",
                     "represented_positive_loci", "coverage_percent", "positive_yield_percent")
paired_fields <- c("assessable_loci", "positive_loci", "both", "test_only", "reference_only", "neither",
                   "difference_pp", "ci_low_pp", "ci_high_pp", "contributing_chromosomes")
saved_sign <- read_run(a4, "coverage_by_shortlist.tsv")
saved_sign_paired <- read_run(a4, "paired_coverage.tsv")
setnames(saved_sign, "concordant_positive_loci", "positive_loci")
setnames(saved_sign_paired, "concordant_positive_loci", "positive_loci")
compare(cover[lead_version == "frozen" & outcome == "sign_concordance"], saved_sign,
        c("cohort", "scope", "threshold", "shortlist"), coverage_fields)
compare(paired[lead_version == "frozen" & outcome == "sign_concordance" & reference == "discovery"], saved_sign_paired,
        c("cohort", "scope", "threshold", "test", "reference"), paired_fields)
cat("PASS both sign thresholds reproduce archived coverage and paired bootstrap intervals\n")

for (width in c(500000L, 250000L)) {
  prefix <- paste0(width / 1000L, "kb")
  saved_cover <- read_run(a5, file.path(prefix, "coverage_by_shortlist.tsv"), "run_002")
  saved_paired <- read_run(a5, file.path(prefix, "paired_coverage.tsv"), "run_002")
  compare(cover[lead_version == "frozen" & outcome == "concordant_coloc" & half_window_bp == width],
          saved_cover[outcome == "concordant_coloc"], c("cohort", "scope", "shortlist"),
          c(coverage_fields, "yield_ci_low_percent", "yield_ci_high_percent", "yield_valid_bootstrap_draws"))
  compare(paired[lead_version == "frozen" & outcome == "concordant_coloc" & half_window_bp == width],
          saved_paired[outcome == "concordant_coloc"], c("cohort", "scope", "test", "reference"), paired_fields)
}
cat("PASS both archived concordant coloc widths reproduce counts, yields and intervals\n")

frozen_05b <- read_run("06_Sensitivity_analyses/List_size", "sensitivity_summary.tsv")[analysis == "05B"]
got <- index_paired[lead_version == "frozen" & cohort == "PheWeb 411.4" & scope == "all_assessable" &
                    test == "original_hub" & reference == "discovery"]
check_cols <- c("difference_pp", "ci_low_pp", "ci_high_pp", "contributing_chromosomes")
stopifnot(isTRUE(all.equal(unlist(got[, ..check_cols]), unlist(frozen_05b[, ..check_cols]), tolerance = 1e-11)),
          isTRUE(all.equal(got$test_percent, frozen_05b$hub_percent, tolerance = 1e-11)),
          isTRUE(all.equal(got$reference_percent, frozen_05b$discovery_percent, tolerance = 1e-11)),
          got$valid_bootstrap_draws == frozen_05b$valid_resamples)
cat("PASS archived full-PheWeb 05B concordance indices and paired bootstrap interval\n")

for (name in c("coverage_by_shortlist", "paired_coverage", "matched_lead_p_index", "matched_lead_p_contrasts")) {
  data <- switch(name, coverage_by_shortlist = cover, paired_coverage = paired,
                 matched_lead_p_index = index, matched_lead_p_contrasts = index_paired)
  fwrite(data, file.path(out, paste0(name, ".tsv")), sep = "\t", na = "NA")
}
cat("PASS 9 frozen lists, 2 cohorts, full/shared sets, 2,000 chromosome-block resamples, seed 43042\n")
