# Score both 52-gene hub lists on the coronary locus results.
source("02_Methods/03_Networks_and_hubs/compare_rankings.R")

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
out <- args[[1L]]
base <- "03_Results/Step_outputs/02_LDL_loci_and_candidate_genes/Candidate_genes/run_001"
cohort <- "03_Results/Step_outputs/04_Coronary_evidence/FinnGen_regional_benchmark/run_001"
stopifnot(file.exists(file.path(out, "integrated_freeze.json")))
original <- fread(file.path(base, "hub_shortlist.tsv"))$gene
expanded <- fread(file.path(out, "expanded_hub_shortlist.tsv"))$gene
original_links <- fread(file.path(base, "locus_gene_assignments.tsv"))
expanded_links <- fread(file.path(out, "locus_gene_assignments.tsv"))
joint <- fread(file.path(cohort, "cross_cohort_locus_status.tsv"))
windows <- fread(file.path(base, "locus_windows.tsv"))
old <- fread(file.path(cohort, "cohort_coverage.tsv"))

stopifnot(length(original) == 52L, length(expanded) == 52L,
          !anyDuplicated(joint$locus), nrow(joint) == 274L,
          identical(joint$lead_key, windows$lead_key[match(joint$locus, windows$locus)]))
joint[, original_hub := locus %in% original_links[gene %in% original, locus]]
joint[, expanded_hub := locus %in% expanded_links[gene %in% expanded, locus]]
stopifnot(identical(joint$original_hub, joint$represented_hub))
joint[, `:=`(original_gene_symbols = "", expanded_gene_symbols = "")]
joint[original_links[gene %in% original, .(symbols = paste(sort(unique(symbol)), collapse = ",")), by = locus],
      on = "locus", original_gene_symbols := i.symbols]
joint[expanded_links[gene %in% expanded, .(symbols = paste(sort(unique(symbol)), collapse = ",")), by = locus],
      on = "locus", expanded_gene_symbols := i.symbols]
controls <- joint[pheweb_assessment == "reserved_control" | finngen_assessment == "reserved_control"]
stopifnot(nrow(controls) == 2L, setequal(controls$control, c("PCSK9", "HMGCR")),
          all(controls$pheweb_assessment == "reserved_control" & controls$finngen_assessment == "reserved_control"))
save_table(joint, file.path(out, "integrated_coronary_loci.tsv"))
save_table(controls, file.path(out, "integrated_control_loci.tsv"))

score <- function(label, status_field, scope_name) {
  analysis <- joint[get(status_field) %in% c("coronary_positive", "coronary_no_genomewide_hit")]
  if (scope_name == "shared_assessable") analysis <- analysis[shared_assessable == TRUE]
  positive <- analysis[get(status_field) == "coronary_positive"]
  n <- nrow(positive)
  stopifnot(n > 0L)
  baseline <- old[cohort == label & scope == scope_name]
  # Hold locus ascertainment and the original reference shortlist fixed.
  stopifnot(nrow(baseline) == 1L, n == baseline$coronary_positive_loci,
            nrow(analysis) == baseline$assessable_mapped_noncontrol_loci,
            sum(positive$original_hub) == baseline$hub_represented)
  counts <- positive[, .(both = sum(original_hub & expanded_hub),
                         original_only = sum(original_hub & !expanded_hub),
                         expanded_only = sum(!original_hub & expanded_hub),
                         neither = sum(!original_hub & !expanded_hub))]
  blocks <- positive[, .(loci = .N, delta = sum(as.integer(expanded_hub) - as.integer(original_hub))), by = chrom38]
  estimates <- setNames(c(NA_real_, NA_real_), c("ci_low_pp", "ci_high_pp"))
  if (nrow(blocks) >= 2L) {
    set.seed(43042L)
    runs <- replicate(2000L, {
      sampled <- sample.int(nrow(blocks), replace = TRUE)
      100 * sum(blocks$delta[sampled]) / sum(blocks$loci[sampled])
    })
    estimates[] <- quantile(runs, c(0.025, 0.975))
  }
  data.table(cohort = label, scope = scope_name, genes_per_shortlist = 52L,
             assessable_loci = nrow(analysis), coronary_positive_loci = n,
             original_covered = sum(positive$original_hub), expanded_covered = sum(positive$expanded_hub),
             counts, difference_pp = 100 * sum(blocks$delta) / n,
             ci_low_pp = estimates[1L], ci_high_pp = estimates[2L],
             chromosomes = nrow(blocks))
}

cohorts <- c("PheWeb 411.4" = "pheweb_assessment", "FinnGen R13" = "finngen_assessment")
comparison <- rbindlist(lapply(names(cohorts), function(label) {
  rbindlist(lapply(c("all_assessable", "shared_assessable"), function(scope) score(label, cohorts[[label]], scope)))
}))
save_table(comparison, file.path(out, "integrated_cohort_comparison.tsv"))
print(comparison)
