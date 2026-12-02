#!/usr/bin/env Rscript
# Score agreement in lead-variant direction for each gene list.

library(data.table)
setDTthreads(1L)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, dir.exists(args[1L]))
out <- args[1L]
results <- "03_Results/Step_outputs"
discovery <- file.path(results, "02_LDL_loci_and_candidate_genes/Candidate_genes/run_001")
degree <- file.path(results, "05_Comparator_lists/Hub_coverage_comparators/run_001")
sensitivity <- file.path(results, "06_Sensitivity_analyses/Nomination_and_ranking/run_001")
top52 <- file.path(results, "05_Comparator_lists/Top_loci_list/run_001")
outcomes <- fread(file.path(out, "lead_concordance.tsv"))
original_links <- fread(file.path(discovery, "locus_gene_assignments.tsv"))
expanded_links <- fread(file.path(sensitivity, "gene_locus_assignments.tsv"))
expanded_lists <- fread(file.path(sensitivity, "shortlists.tsv"))
members <- split(expanded_lists$gene, expanded_lists$shortlist)
members$discovery <- fread(file.path(discovery, "discovery_shortlist.tsv"))$gene
top <- fread(file.path(top52, "top52_loci.tsv"))
members$TOP52_LOCI <- top$gene
methods <- c("original_hub", "discovery", "original_degree", "both_hub", "magma_hub",
             "spredixcan_hub", "expanded_hub", "expanded_degree", "TOP52_LOCI")
stopifnot(setequal(names(members), methods),
          all(lengths(members) == 52L), all(vapply(members, uniqueN, integer(1)) == 52L),
          setequal(members$original_hub, fread(file.path(discovery, "hub_shortlist.tsv"))$gene),
          setequal(members$original_degree, fread(file.path(degree, "degree_only_shortlist.tsv"))$gene),
          uniqueN(top$locus) == 52L)
represented <- list()
for (id in methods) {
  links <- if (id %in% c("original_hub", "discovery", "original_degree")) original_links else expanded_links
  represented[[id]] <- if (id == "TOP52_LOCI") top$locus else unique(links[gene %in% members[[id]], locus])
  if (id != "TOP52_LOCI") stopifnot(all(members[[id]] %in% links$gene))
}
joint <- fread(file.path(results, "04_Coronary_evidence/FinnGen_regional_benchmark/run_001/cross_cohort_locus_status.tsv"))
stopifnot(identical(joint$locus %in% represented$original_hub, joint$represented_hub),
          identical(joint$locus %in% represented$discovery, joint$represented_baseline))
cat("PASS 9 distinct frozen shortlists, 52 genes each, with original aliases and archived locus coverage verified\n")

# Same chromosome grouping and paired percentile bootstrap as analysis 14.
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

cutoffs <- c(nominal = 0.05, bonferroni_266 = 0.05 / 266)
scopes <- c(all_assessable = "full_eligible", shared_assessable = "shared_eligible")
coverage <- contrasts <- list()
for (label in c("PheWeb 411.4", "FinnGen R13")) {
  cohort_leads <- outcomes[cohort == label][order(locus)]
  stopifnot(nrow(cohort_leads) == 273L, !anyDuplicated(cohort_leads$locus),
            all(cohort_leads$shared_eligible <= cohort_leads$full_eligible),
            all(cohort_leads$positive_bonferroni_266 <= cohort_leads$positive_nominal, na.rm = TRUE))
  for (scope in names(scopes)) {
    field <- scopes[[scope]]
    eligible <- cohort_leads[get(field) == 1L]
    stopifnot(all(eligible$control == "" | is.na(eligible$control)))
    for (cutoff in names(cutoffs)) {
      positive_field <- paste0("positive_", cutoff)
      stopifnot(!anyNA(eligible[[positive_field]]))
      positive <- eligible[get(positive_field) == 1L]
      ref <- positive$locus %in% represented$discovery
      n <- nrow(positive)
      for (id in methods) {
        test <- positive$locus %in% represented[[id]]
        covered_eligible <- sum(eligible$locus %in% represented[[id]])
        covered_positive <- sum(test)
        coverage[[length(coverage) + 1L]] <- data.table(
          analysis_class = "exploratory", cohort = label, scope = scope, threshold = cutoff,
          p_cutoff_exclusive = cutoffs[[cutoff]], shortlist = id, shortlist_genes = length(members[[id]]),
          assessable_loci = nrow(eligible), concordant_positive_loci = n,
          represented_assessable_loci = covered_eligible, represented_positive_loci = covered_positive,
          coverage_percent = percentage(covered_positive, n),
          positive_yield_percent = percentage(covered_positive, covered_eligible))
        if (id == "discovery") next
        delta <- as.integer(test) - as.integer(ref)
        interval <- paired_interval(positive$chrom38, delta)
        contrasts[[length(contrasts) + 1L]] <- data.table(
          analysis_class = "exploratory", cohort = label, scope = scope, threshold = cutoff,
          reference = "discovery", test = id, assessable_loci = nrow(eligible), concordant_positive_loci = n,
          reference_covered = sum(ref), test_covered = covered_positive,
          both = sum(ref & test), test_only = sum(test & !ref), reference_only = sum(ref & !test),
          neither = sum(!test & !ref), difference_pp = percentage(sum(delta), n),
          ci_low_pp = interval[1L], ci_high_pp = interval[2L], contributing_chromosomes = uniqueN(positive$chrom38))
      }
    }
  }
}
summary <- rbindlist(coverage)
paired <- rbindlist(contrasts)
stopifnot(nrow(summary) == 72L, nrow(paired) == 64L,
          all(paired$both + paired$test_only + paired$reference_only + paired$neither == paired$concordant_positive_loci))
fwrite(summary, file.path(out, "coverage_by_shortlist.tsv"), sep = "\t", na = "NA")
fwrite(paired, file.path(out, "paired_coverage.tsv"), sep = "\t", na = "NA")
cat("PASS both thresholds, four cohort scopes, 72 coverage rows and 64 paired bootstrap contrasts\n")
