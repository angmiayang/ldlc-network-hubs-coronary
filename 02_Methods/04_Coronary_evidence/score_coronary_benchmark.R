# Compare the gene lists on the loci with regional coronary evidence.
source("02_Methods/03_Networks_and_hubs/compare_rankings.R")

score_locus_benchmark <- function(discovery, output) {
  stopifnot(file.exists(file.path(discovery, "freeze_manifest.json")),
            file.exists(file.path(output, "coronary_input_qc.json")))
  gate <- fread(file.path(discovery, "rank_gate.tsv"))
  stopifnot(identical(gate$status, "shortlist_gate_passed"))
  loci <- fread(file.path(discovery, "locus_windows.tsv"))
  coronary <- fread(file.path(output, "coronary_windows.tsv"))
  genes <- fread(file.path(discovery, "candidate_rankings.tsv"))
  assignments <- fread(file.path(discovery, "locus_gene_assignments.tsv"))
  stopifnot(!anyDuplicated(coronary$locus), setequal(coronary$locus, loci$locus),
            sum(genes$in_hub) == gate$genes_per_shortlist, sum(genes$in_baseline) == gate$genes_per_shortlist)
  result <- merge(loci, coronary, by = "locus", all.x = TRUE)
  result <- merge(result, summarise_loci(genes, assignments), by = "locus", all.x = TRUE)
  for (field in c("candidate_mapped", "represented_hub", "represented_baseline")) {
    set(result, which(is.na(result[[field]])), field, FALSE)
  }
  result[, assessment := fcase(!is.na(control) & control != "", "reserved_control",
                                window_status != "ready", window_status,
                                !candidate_mapped, "no_nominated_gene",
                                default = coronary_status)]
  save_table(result, file.path(output, "coronary_locus_status.tsv"))
  save_table(result[assessment == "reserved_control"], file.path(output, "control_loci.tsv"))
  eligible <- result[assessment == "coronary_positive"]
  n <- nrow(eligible)
  both <- sum(eligible$represented_hub & eligible$represented_baseline)
  hub_only <- sum(eligible$represented_hub & !eligible$represented_baseline)
  baseline_only <- sum(eligible$represented_baseline & !eligible$represented_hub)
  blocks <- eligible[, .(loci = .N, delta = sum(as.integer(represented_hub) - as.integer(represented_baseline))),
                     by = chrom38]
  interval <- c(NA_real_, NA_real_)
  if (nrow(blocks) >= 2L) {
    set.seed(43042L)
    replicate_delta <- replicate(2000L, {
      sampled <- sample.int(nrow(blocks), replace = TRUE)
      100 * sum(blocks$delta[sampled]) / sum(blocks$loci[sampled])
    })
    interval <- as.numeric(quantile(replicate_delta, c(0.025, 0.975)))
  }
  primary <- data.table(genes_per_shortlist = gate$genes_per_shortlist, all_frozen_loci = nrow(result),
                        assessable_mapped_noncontrol_loci = sum(result$assessment %in% c("coronary_positive", "coronary_no_genomewide_hit")),
                        coronary_positive_loci = n, baseline_represented = both + baseline_only, hub_represented = both + hub_only,
                        both = both, baseline_only = baseline_only, hub_only = hub_only, neither = n - both - baseline_only - hub_only,
                        baseline_percent = if (n) 100 * (both + baseline_only) / n else NA_real_,
                        hub_percent = if (n) 100 * (both + hub_only) / n else NA_real_,
                        difference_pp = if (n) 100 * (hub_only - baseline_only) / n else NA_real_,
                        ci_low_pp = interval[1L], ci_high_pp = interval[2L], contributing_chromosomes = nrow(blocks))
  save_table(primary, file.path(output, "primary_benchmark.tsv"))
  print(primary)
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: score_coronary_benchmark.R DISCOVERY_RUN CORONARY_RUN")
score_locus_benchmark(args[[1]], args[[2]])
