# Independently rescore the comparator gene sets.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: validate_hub_coverage_comparators.R ANALYSIS_RUN")
output <- args[[1L]]
discovery <- "03_Results/Step_outputs/02_LDL_loci_and_candidate_genes/Candidate_genes/run_001"
read_table <- function(folder, name) read.delim(file.path(folder, name), na.strings = c("NA", ""))
genes <- read_table(discovery, "candidate_rankings.tsv")
loci <- read_table(discovery, "locus_windows.tsv")
assignments <- read_table(discovery, "locus_gene_assignments.tsv")
hubs <- read_table(discovery, "hub_shortlist.tsv")$gene
baseline <- read_table(discovery, "discovery_shortlist.tsv")$gene
pool <- genes[!is.na(genes$degree) & genes$degree > 0, ]
top_degree <- head(pool[order(-pool$degree, pool$gene), "gene"], 52L)
stopifnot(identical(read_table(output, "degree_only_shortlist.tsv")$gene, top_degree),
          length(hubs) == 52L, length(baseline) == 52L, nrow(pool) == 468L)

non_controls <- assignments[!assignments$locus %in% loci$locus[!is.na(loci$control)], ]
opportunity <- table(non_controls$gene)
number <- as.integer(opportunity[pool$gene])
number[is.na(number)] <- 0L
stratum <- setNames(paste(pool$degree, number, sep = ":"), pool$gene)
required <- table(stratum[hubs])
support <- table(stratum)[names(required)]
gate <- read_table(output, "matching_strata.tsv")
key <- paste(gate$degree, gate$nominated_noncontrol_loci, sep = ":")
stopifnot(setequal(key, names(required)), identical(gate$available_genes, as.integer(support[key])),
          identical(gate$hubs_required, as.integer(required[key])),
          all(gate$non_hubs_available == gate$available_genes - gate$hubs_required),
          all(gate$forced_hubs == ifelse(gate$non_hubs_available == 0L, gate$hubs_required, 0L)),
          all(gate$minimum_hub_overlap == pmax(0L, gate$hubs_required - gate$non_hubs_available)))

draws <- read.delim(gzfile(file.path(output, "random_set_draws.tsv.gz")))
uniform <- which(draws$reference == "uniform")
matched <- which(draws$reference == "exact_matched")
stopifnot(nrow(draws) == 20000L, identical(draws$draw[uniform], 1:10000), identical(draws$draw[matched], 1:10000))
members <- strsplit(draws$gene_ids, ",", fixed = TRUE)
stopifnot(all(lengths(members) == 52L), all(unlist(members, use.names = FALSE) %in% pool$gene),
          !any(vapply(members, anyDuplicated, integer(1L)) > 0L))
observed_overlap <- vapply(members, function(x) length(intersect(x, hubs)), integer(1L))
stopifnot(identical(draws$hub_overlap, observed_overlap))
recount <- vapply(members[matched], function(x) {
  tabulate(match(stratum[x], names(required)), nbins = length(required))
}, integer(length(required)))
stopifnot(all(recount == as.integer(required)), min(observed_overlap[matched]) >= sum(gate$minimum_hub_overlap))

assigned <- split(assignments$locus, assignments$gene)
covered_loci <- function(x) unique(unlist(assigned[x], use.names = FALSE))
represented <- lapply(members, covered_loci)
status <- read_table("03_Results/Step_outputs/04_Coronary_evidence/FinnGen_regional_benchmark/run_001", "cross_cohort_locus_status.tsv")
summary <- read_table(output, "coverage_comparisons.tsv")
stopifnot(identical(summary$cohort, c("PheWeb 411.4", "FinnGen R13")), all(summary$genes_per_shortlist == 52L))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

for (i in seq_len(nrow(summary))) {
  status_field <- c("pheweb_assessment", "finngen_assessment")[i]
  outcome <- status[status[[status_field]] == "coronary_positive", ]
  eligible <- outcome$locus
  count <- function(x) sum(eligible %in% x)
  totals <- vapply(represented, count, integer(1L))
  draw_field <- c("pheweb_covered", "finngen_covered")[i]
  stopifnot(identical(totals, draws[[draw_field]]))
  h <- eligible %in% covered_loci(hubs)
  d <- eligible %in% covered_loci(top_degree)
  b <- eligible %in% covered_loci(baseline)
  delta <- as.integer(h) - as.integer(d)
  chromosomes <- unique(outcome$chrom38)
  block_rows <- lapply(chromosomes, function(chr) which(outcome$chrom38 == chr))
  set.seed(43042L)
  bootstrap <- replicate(2000L, {
    sampled <- sample.int(length(block_rows), replace = TRUE)
    100 * mean(delta[unlist(block_rows[sampled], use.names = FALSE)])
  })
  ci <- quantile(bootstrap, c(0.025, 0.975), type = 7L, names = FALSE)
  uniform_scores <- totals[uniform]
  matched_scores <- totals[matched]
  rang <- function(x) sort(x)[c(250L, 5000L, 9750L)]
  percentile <- function(x, value) 100 * (sum(x < value) + sum(x == value) / 2) / length(x)
  expected <- c(coronary_positive_loci = length(eligible), hub_represented = sum(h), degree_represented = sum(d),
                discovery_represented = sum(b), both_hub_and_degree = sum(h & d), hub_only = sum(h & !d),
                degree_only = sum(d & !h), neither = sum(!h & !d), hub_minus_degree_pp = 100 * mean(delta),
                ci_low_pp = ci[1L], ci_high_pp = ci[2L], contributing_chromosomes = length(chromosomes),
                setNames(rang(uniform_scores), c("uniform_p025", "uniform_median", "uniform_p975")),
                uniform_hub_percentile = percentile(uniform_scores, sum(h)),
                uniform_degree_percentile = percentile(uniform_scores, sum(d)),
                uniform_discovery_percentile = percentile(uniform_scores, sum(b)),
                setNames(rang(matched_scores), c("matched_p025", "matched_median", "matched_p975")),
                matched_hub_percentile = percentile(matched_scores, sum(h)))
  comparison <- all.equal(expected, unlist(summary[i, names(expected)], use.names = TRUE), tolerance = 1e-12)
  if (!isTRUE(comparison)) stop(summary$cohort[i], ": ", comparison)
  cat(sprintf("PASS: %s paired counts, interval, reference percentiles and all 20,000 scores reproduced.\n", summary$cohort[i]))
}
cat("PASS: all sets have 52 distinct connected genes, exact strata counts and recorded hub overlap.\n")
