#!/usr/bin/env Rscript
# Score the gene lists on the re-centred locus windows.

library(data.table)
setDTthreads(1L)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, all(dir.exists(args)))
inputs <- args[1L]
out <- args[2L]
read_run <- function(folder, filename, run = "run_001") fread(file.path("03_Results/Step_outputs", folder, run, filename))
a22 <- "06_Sensitivity_analyses/Lead_selection"
a5 <- "04_Coronary_evidence/Colocalisation"
discovery_run <- "02_LDL_loci_and_candidate_genes/Candidate_genes"
methods <- c("original_hub", "discovery", "original_degree", "both_hub", "magma_hub", "spredixcan_hub",
             "expanded_hub", "expanded_degree", "TOP52_LOCI")
renominated <- c("original_hub", "discovery", "TOP52_LOCI")
cohorts <- c("PheWeb 411.4", "FinnGen R13")
scopes <- c(all_assessable = "full_eligible", shared_assessable = "shared_eligible")

# Load the approved chromosome-resampling and interval functions without running the Part A entry point.
helpers <- c("interval", "draw_blocks", "percentage", "compare")
for (expr in parse("02_Methods/06_Sensitivity_analyses/score_lead_selection_sensitivity.R")) {
  if (is.call(expr) && identical(expr[[1L]], quote(`<-`)) && is.symbol(expr[[2L]]) &&
      as.character(expr[[2L]]) %in% helpers) eval(expr)
}
stopifnot(all(vapply(helpers, exists, logical(1L), envir = .GlobalEnv, inherits = FALSE)))
source("02_Methods/03_Networks_and_hubs/compare_rankings.R")
source("02_Methods/04_Coronary_evidence/score_corrected_window_random_sets.R")

original_links <- read_run(discovery_run, "locus_gene_assignments.tsv")
expanded_links <- read_run("06_Sensitivity_analyses/Nomination_and_ranking", "gene_locus_assignments.tsv")
expanded_members <- read_run("06_Sensitivity_analyses/Nomination_and_ranking", "shortlists.tsv")
frozen_genes <- read_run(discovery_run, "candidate_rankings.tsv")
top <- read_run("05_Comparator_lists/Top_loci_list", "top52_loci.tsv")
members <- split(expanded_members$gene, expanded_members$shortlist)
members$discovery <- read_run(discovery_run, "discovery_shortlist.tsv")$gene
members$TOP52_LOCI <- top$gene
stopifnot(setequal(names(members), methods), all(lengths(members) == 52L),
          all(vapply(members, uniqueN, integer(1)) == 52L), uniqueN(top$locus) == 52L,
          length(unique(lapply(members, sort))) == 9L,
          setequal(members$original_hub, read_run(discovery_run, "hub_shortlist.tsv")$gene),
          setequal(members$original_degree, read_run("05_Comparator_lists/Hub_coverage_comparators", "degree_only_shortlist.tsv")$gene))
represented <- setNames(lapply(methods, function(id) {
  if (id == "TOP52_LOCI") return(top$locus)
  links <- if (id %in% c("discovery", "original_hub", "original_degree")) original_links else expanded_links
  stopifnot(all(members[[id]] %in% links$gene))
  unique(links[gene %in% members[[id]], locus])
}), methods)
joint <- read_run("04_Coronary_evidence/FinnGen_regional_benchmark", "cross_cohort_locus_status.tsv")
stopifnot(identical(joint$locus %in% represented$original_hub, joint$represented_hub),
          identical(joint$locus %in% represented$discovery, joint$represented_baseline))

revised_links <- fread(file.path(inputs, "renominated_links.tsv"))
revised_audit <- fread(file.path(inputs, "renominated_membership_audit.tsv"))
revised <- revised_audit[nzchar(hypothetical_gene) & !is.na(hypothetical_gene)]
revised_members <- split(revised$hypothetical_gene, revised$shortlist)
revised_graph <- network_ranks(unique(revised_links$gene), fread(file.path(inputs, "renominated_string_edges.tsv")))
stopifnot(setequal(revised_graph$hubs, revised_members$original_hub),
          all(members$original_hub %in% revised_members$original_hub),
          length(revised_members$original_hub) == 53L,
          length(revised_members$discovery) == 52L, length(revised_members$TOP52_LOCI) == 52L)
new_ids <- paste0("renominated_", renominated)
for (i in seq_along(renominated)) {
  name <- renominated[i]
  key <- new_ids[i]
  members[[key]] <- revised_members[[name]]
  represented[[key]] <- if (name == "TOP52_LOCI") revised[shortlist == name, hypothetical_locus] else
    unique(revised_links[gene %in% revised_members[[name]], locus])
}

list_info <- data.table(list_id = c(methods, new_ids), shortlist = c(methods, renominated),
                        membership_version = c(rep("frozen", 9L), rep("renominated", 3L)),
                        list_size = unname(lengths(members[c(methods, new_ids)])))
stopifnot(all(vapply(represented, length, integer(1L)) > 0L))
frozen_contrasts <- rbind(
  data.table(test_id = setdiff(methods, "discovery"), reference_id = "discovery"),
  data.table(test_id = "original_hub", reference_id = c("TOP52_LOCI", "original_degree"))
)
revised_contrasts <- data.table(test_id = new_ids, reference_id = renominated)

outcomes <- fread(file.path(inputs, "locus_outcomes.tsv"))
setorder(outcomes, lead_version, cohort, half_window_bp, locus)
stopifnot(nrow(outcomes) == 2184L, uniqueN(outcomes, by = c("lead_version", "cohort", "half_window_bp", "locus")) == 2184L,
          all(outcomes$positive_bonferroni_266 <= outcomes$positive_nominal, na.rm = TRUE))
outcomes[, control := fcoalesce(control, "")]
stopifnot(all(outcomes$full_eligible == (outcomes$exact_usable_lead == 1L & outcomes$control == "")))
outcomes[, fit_ok := primary_fit_status == "ok" & p12_sensitivity_fit_status == "ok"]
stopifnot(all(outcomes[fit_ok == TRUE, is.finite(primary_PP.H4) & is.finite(p12_sensitivity_PP.H4)]))
outcomes[, coloc_full_eligible := full_eligible == 1L & fit_ok]
outcomes[, coloc_shared_eligible := shared_eligible == 1L & all(fit_ok), by = .(lead_version, half_window_bp, locus)]
outcomes[, joint_exact_match := all(exact_usable_lead == 1L), by = .(lead_version, half_window_bp, locus)]
stopifnot(all(outcomes$shared_eligible == (outcomes$joint_exact_match & outcomes$control == "")))
universe <- sort(unique(outcomes[control == "", locus]))
stopifnot(length(universe) == 271L)
pilot <- read_run("04_Coronary_evidence/FinnGen_lead_coverage", "lead_coverage.tsv")
original_finn <- outcomes[lead_version == "frozen" & cohort == "FinnGen R13" & half_window_bp == 500000L]
stopifnot(nrow(original_finn) == 273L,
          identical(original_finn$exact_usable_lead == 1L, pilot$status[match(original_finn$locus, pilot$locus)] == "matched"))
fwrite(outcomes[control != ""], file.path(out, "control_summary.tsv"), sep = "\t", na = "NA")
cat("PASS Analysis 07 exact lead status for all 273 mapped FinnGen loci and both controls\n")

random_contexts <- prepare_random_references(
  out, universe, frozen_genes, original_links, revised_graph$centrality, revised_links,
  members$original_hub, revised_members$original_hub,
  "03_Results/Step_outputs/05_Comparator_lists/Hub_coverage_comparators/run_001/random_set_draws.tsv.gz"
)
meta_row <- function(version, cohort, scope, outcome, width = NA_integer_, criterion = "") {
  data.table(analysis_class = "exploratory", lead_version = version, cohort = cohort, scope = scope,
             outcome = outcome, half_window_bp = width, criterion = criterion, reference_distribution = "")
}
list_incidence <- function(loci, info) {
  out <- lapply(info$list_id, function(id) loci %in% represented[[id]])
  matrix(unlist(out, use.names = FALSE), nrow = length(loci), ncol = nrow(info),
         dimnames = list(NULL, info$list_id))
}
position_matrix <- function(x, chromosome, weights) {
  if (!length(chromosome)) return(matrix(0, nrow = ncol(x), ncol = ncol(weights)))
  crossprod(rowsum(x * 1L, chromosome, reorder = FALSE), weights)
}
point_estimates <- function(counts, denominator) {
  ifelse(denominator > 0, 100 * counts / denominator, NA_real_)
}
paired_estimates <- function(meta, metric, point, draws, contrasts, n_chr) {
  stopifnot(all(c(contrasts$test_id, contrasts$reference_id) %in% names(point)))
  rbindlist(lapply(seq_len(nrow(contrasts)), function(i) {
    a <- contrasts$test_id[i]
    b <- contrasts$reference_id[i]
    delta <- draws[a, ] - draws[b, ]
    count_chromosomes <- if (length(n_chr) == 1L) n_chr else n_chr[i]
    ci <- interval(delta, count_chromosomes)
    ref <- list_info[match(b, list_info$list_id)]
    test <- list_info[match(a, list_info$list_id)]
    cbind(meta, data.table(metric = metric, test = test$shortlist, reference = ref$shortlist,
                           test_membership = test$membership_version, reference_membership = ref$membership_version,
                           test_estimate = unname(point[a]), reference_estimate = unname(point[b]),
                           difference_pp = unname(point[a] - point[b]), ci_low_pp = ci[1L], ci_high_pp = ci[2L],
                           contributing_chromosomes = count_chromosomes,
                           valid_bootstrap_draws = sum(is.finite(delta))))
  }))
}

score_binary <- function(x, positive, info, meta, specs) {
  stopifnot(!anyNA(positive), all(x$control == ""))
  observed <- list_incidence(x$locus, info)
  chr <- x$chrom38
  pos_chr <- chr[positive]
  pos_obs <- observed[positive, , drop = FALSE]
  n_pos <- sum(positive)
  covered <- colSums(pos_obs)
  represented_count <- colSums(observed)
  cover <- setNames(point_estimates(covered, rep(n_pos, length(covered))), names(covered))
  yield <- setNames(point_estimates(covered, represented_count), names(covered))
  if (n_pos > 0L) {
    w <- draw_blocks(pos_chr)
    cover_den <- position_matrix(matrix(1L, nrow = n_pos, ncol = 1L), pos_chr, w)[1L, ]
    cover_draws <- sweep(100 * position_matrix(pos_obs, pos_chr, w), 2L, cover_den, "/")
  } else {
    cover_draws <- matrix(numeric(), nrow = length(cover), ncol = 0L)
  }
  w <- draw_blocks(chr)
  yield_den <- position_matrix(observed, chr, w)
  yield_num <- position_matrix(observed & positive, chr, w)
  yield_draws <- 100 * yield_num / yield_den
  dimnames(cover_draws) <- list(info$list_id, NULL)
  dimnames(yield_draws) <- list(info$list_id, NULL)
  rows <- rbindlist(lapply(seq_len(nrow(info)), function(i) {
    id <- info$list_id[i]
    yield_chr <- uniqueN(chr[observed[, i]])
    ci_cover <- interval(cover_draws[id, ], uniqueN(pos_chr))
    ci_yield <- interval(yield_draws[id, ], yield_chr)
    cbind(meta, info[i], data.table(
      assessable_loci = nrow(x), positive_loci = n_pos,
      represented_assessable_loci = unname(represented_count[id]), represented_positive_loci = unname(covered[id]),
      coverage_percent = unname(cover[id]), ci_low_coverage = ci_cover[1L], ci_high_coverage = ci_cover[2L],
      positive_yield_percent = unname(yield[id]), ci_low_yield = ci_yield[1L], ci_high_yield = ci_yield[2L],
      coverage_chromosomes = uniqueN(pos_chr), yield_chromosomes = yield_chr,
      coverage_valid_draws = sum(is.finite(cover_draws[id, ])), yield_valid_bootstrap_draws = sum(is.finite(yield_draws[id, ]))))
  }))
  coverage_pairs <- paired_estimates(meta, "coverage", cover, cover_draws, specs, uniqueN(pos_chr))
  yield_pair_chromosomes <- vapply(seq_len(nrow(specs)), function(i) {
    uniqueN(chr[observed[, specs$test_id[i]] | observed[, specs$reference_id[i]]])
  }, integer(1L))
  yield_pairs <- paired_estimates(meta, "positive_yield", yield, yield_draws, specs, yield_pair_chromosomes)
  coverage_pairs[, `:=`(
    both = vapply(seq_len(nrow(specs)), function(i) sum(pos_obs[, specs$test_id[i]] & pos_obs[, specs$reference_id[i]]), integer(1L)),
    test_covered = as.integer(covered[specs$test_id]), reference_covered = as.integer(covered[specs$reference_id]),
    positive_loci = n_pos, assessable_loci = nrow(x))]
  coverage_pairs[, `:=`(test_only = test_covered - both, reference_only = reference_covered - both,
                         neither = n_pos - test_covered - reference_covered + both)]
  list(scores = rows, pairs = rbindlist(list(coverage_pairs, yield_pairs), fill = TRUE), observed = observed)
}

score_index <- function(x, info, meta, specs) {
  p <- x$coronary_anchor_p
  stopifnot(all(is.finite(p) & p >= 0 & p <= 1))
  observed <- list_incidence(x$locus, info)
  statistic <- function(indices) {
    selected <- observed[indices, , drop = FALSE]
    n <- colSums(selected)
    other <- nrow(selected) - n
    evidence_rank <- rank(-p[indices], ties.method = "average")
    setNames(100 * (colSums(selected * evidence_rank) - n * (n + 1) / 2) / (n * other), info$list_id)
  }
  point <- statistic(seq_len(nrow(x)))
  blocks <- split(seq_len(nrow(x)), x$chrom38)
  set.seed(43042L)
  draws <- replicate(2000L, statistic(unlist(blocks[sample.int(length(blocks), replace = TRUE)], use.names = FALSE)))
  rows <- rbindlist(lapply(seq_len(nrow(info)), function(i) {
    id <- info$list_id[i]
    ci <- interval(draws[id, ], length(blocks))
    cbind(meta, info[i], data.table(assessable_loci = nrow(x), represented = sum(observed[, i]),
                                  matched_lead_p_index_percent = point[[id]], ci_low_percent = ci[1L],
                                  ci_high_percent = ci[2L], contributing_chromosomes = length(blocks),
                                  valid_bootstrap_draws = sum(is.finite(draws[id, ]))))
  }))
  contrast <- paired_estimates(meta, "matched_lead_p_index", point, draws, specs, length(blocks))
  contrast[, assessable_loci := nrow(x)]
  list(scores = rows, pairs = contrast)
}

ordinary <- availability <- indices <- random <- pairs <- list()
for (version in c("frozen", "corrected")) {
  info <- if (version == "frozen") list_info[membership_version == "frozen"] else list_info
  specs <- if (version == "frozen") frozen_contrasts else rbind(frozen_contrasts, revised_contrasts)
  for (label in cohorts) {
    for (scope in names(scopes)) {
      eligible_flag <- scopes[[scope]]
      fit_flag <- if (scope == "all_assessable") "coloc_full_eligible" else "coloc_shared_eligible"
      mapped <- outcomes[lead_version == version & cohort == label & half_window_bp == 500000L & control == ""]
      eligible <- mapped[get(eligible_flag) == 1L]
      avail <- if (scope == "all_assessable") mapped$exact_usable_lead == 1L else mapped$joint_exact_match
      result <- score_binary(mapped, avail, info, meta_row(version, label, scope, "exact_lead_coverage",
                                                          criterion = "unique_usable_key"), specs)
      availability[[length(availability) + 1L]] <- result$scores
      pairs[[length(pairs) + 1L]] <- result$pairs
      result <- score_index(eligible, info, meta_row(version, label, scope, "matched_lead_p_index"), specs)
      indices[[length(indices) + 1L]] <- result$scores
      pairs[[length(pairs) + 1L]] <- result$pairs
      for (threshold in c("nominal", "bonferroni_266")) {
        result <- score_binary(eligible, eligible[[paste0("positive_", threshold)]] == 1L, info,
                               meta_row(version, label, scope, "sign_concordance", criterion = threshold), specs)
        ordinary[[length(ordinary) + 1L]] <- result$scores
        pairs[[length(pairs) + 1L]] <- result$pairs
      }
      for (width in c(500000L, 250000L)) {
        x <- outcomes[lead_version == version & cohort == label & half_window_bp == width & control == ""]
        eligible_width <- x[get(eligible_flag) == 1L]
        fit <- x[get(fit_flag) == TRUE]
        regional <- eligible_width$regional_positive == 1L
        meta <- meta_row(version, label, scope, "regional", width, criterion = "p_below_5e-8")
        result <- score_binary(eligible_width, regional, info, meta, specs)
        ordinary[[length(ordinary) + 1L]] <- result$scores
        pairs[[length(pairs) + 1L]] <- result$pairs
        meta[, outcome := "random_set"]
        ran <- score_random_references(eligible_width, regional, result$observed, info, meta, random_contexts, specs)
        random[[length(random) + 1L]] <- ran$scores
        pairs[[length(pairs) + 1L]] <- ran$paired
        for (prior in c("primary", "p12_sensitivity")) {
          positive <- fit[[paste0(prior, "_PP.H4")]] >= 0.80
          result <- score_binary(fit, positive, info, meta_row(version, label, scope, "coloc", width, prior), specs)
          ordinary[[length(ordinary) + 1L]] <- result$scores[, excluded_for_fit := nrow(eligible_width) - nrow(fit)]
          pairs[[length(pairs) + 1L]] <- result$pairs
        }
        concordant <- fit$primary_PP.H4 >= 0.80 & fit$positive_nominal == 1L
        result <- score_binary(fit, concordant, info,
                               meta_row(version, label, scope, "concordant_coloc", width, "primary"), specs)
        ordinary[[length(ordinary) + 1L]] <- result$scores[, excluded_for_fit := nrow(eligible_width) - nrow(fit)]
        pairs[[length(pairs) + 1L]] <- result$pairs
      }
    }
  }
}
cover <- rbindlist(ordinary, fill = TRUE)
lead_coverage <- rbindlist(availability)
setnames(lead_coverage,
         c("assessable_loci", "positive_loci", "represented_assessable_loci", "represented_positive_loci",
           "coverage_percent", "positive_yield_percent"),
         c("mapped_noncontrol_loci", "matched_noncontrol_loci", "represented_mapped_loci", "represented_matched_loci",
           "matched_locus_share_percent", "within_list_match_percent"))
index <- rbindlist(indices)
random_scores <- rbindlist(random)
paired <- rbindlist(pairs, fill = TRUE)

# Reproduce the saved benchmark rows on the archived or Part A lead records before accepting a comparison.
coverage_fields <- c("assessable_loci", "positive_loci", "represented_assessable_loci",
                     "represented_positive_loci", "coverage_percent", "positive_yield_percent")
paired_fields <- c("assessable_loci", "positive_loci", "both", "test_only", "reference_only", "neither",
                   "difference_pp", "ci_low_pp", "ci_high_pp", "contributing_chromosomes")
pair_keys <- c("cohort", "scope", "threshold", "test", "reference")
part_a_cover <- read_run(a22, "coverage_by_shortlist.tsv")
part_a_paired <- read_run(a22, "paired_coverage.tsv")
as_saved_cover <- cover[membership_version == "frozen", ][, threshold := criterion]
as_saved_paired <- paired[test_membership == "frozen" & reference_membership == "frozen" & metric == "coverage",
                          ][, threshold := criterion]
compare(as_saved_cover[outcome == "sign_concordance"], part_a_cover[outcome == "sign_concordance"],
        c("lead_version", "cohort", "scope", "threshold", "shortlist"), coverage_fields)
compare(as_saved_paired[outcome == "sign_concordance"], part_a_paired[outcome == "sign_concordance"],
        c("lead_version", pair_keys), paired_fields)
cat("PASS archived and corrected Part A sign-concordance rows and intervals\n")

for (w in c(500000L, 250000L)) {
  prefix <- paste0(w / 1000L, "kb")
  saved <- read_run(a5, file.path(prefix, "coverage_by_shortlist.tsv"), "run_002")
  saved_pair <- read_run(a5, file.path(prefix, "paired_coverage.tsv"), "run_002")
  # The saved regional flag in the narrow files used the wide minimum P.
  saved_endpoints <- if (w == 500000L) c("regional", "coloc", "concordant_coloc") else c("coloc", "concordant_coloc")
  for (endpoint in saved_endpoints) {
    old <- saved[outcome == endpoint]
    old_pair <- saved_pair[outcome == endpoint]
    # Analysis 17 supplies an empty prior for regional evidence.
    keys <- c("cohort", "scope")
    if (endpoint == "coloc") {
      old[, threshold := prior]
      old_pair[, threshold := prior]
      keys <- c(keys, "threshold")
    }
    compare(as_saved_cover[lead_version == "frozen" & outcome == endpoint & half_window_bp == w],
            old, c(keys, "shortlist"), c(coverage_fields, "yield_valid_bootstrap_draws"))
    compare(as_saved_paired[lead_version == "frozen" & outcome == endpoint & half_window_bp == w],
            old_pair, c(keys, "test", "reference"), paired_fields)
  }
}
cat("PASS Analysis 17 original wide regional and both-width coloc and concordant-coloc comparisons\n")
saved_index <- read_run(a22, "matched_lead_p_contrasts.tsv")
compare(paired[metric == "matched_lead_p_index" & test_membership == "frozen" & reference_membership == "frozen"],
        saved_index, c("lead_version", "cohort", "scope", "test", "reference"),
        c("assessable_loci", "difference_pp", "ci_low_pp", "ci_high_pp", "contributing_chromosomes", "valid_bootstrap_draws"))
old_index <- read_run("06_Sensitivity_analyses/List_size", "sensitivity_summary.tsv")[analysis == "05B"]
first_index <- paired[metric == "matched_lead_p_index" & lead_version == "frozen" & cohort == "PheWeb 411.4" &
                       scope == "all_assessable" & test == "original_hub" & reference == "discovery"]
stopifnot(isTRUE(all.equal(first_index$test_estimate, old_index$hub_percent, tolerance = 1e-11)),
          isTRUE(all.equal(first_index$reference_estimate, old_index$discovery_percent, tolerance = 1e-11)))
cat("PASS matched-lead P index and paired intervals reproduce Part A and full-PheWeb 05B\n")

saved_random <- read_run("05_Comparator_lists/Hub_coverage_comparators", "coverage_comparisons.tsv")
for (i in seq_len(nrow(saved_random))) {
  row <- saved_random[i]
  sample <- random_scores[lead_version == "frozen" & cohort == row$cohort & scope == "all_assessable" & half_window_bp == 500000L]
  for (ref in c("uniform", "exact_matched")) {
    cells <- sample[reference_distribution == ref]
    name <- if (ref == "exact_matched") "matched" else "uniform"
    expected <- unlist(row[, paste0(name, c("_p025", "_median", "_p975")), with = FALSE], use.names = FALSE)
    got <- unlist(cells[1L, c("reference_p025", "reference_median", "reference_p975"), with = FALSE], use.names = FALSE)
    stopifnot(isTRUE(all.equal(got, expected, tolerance = 1e-11)),
              isTRUE(all.equal(cells[shortlist == "original_hub", midrank_percentile],
                               row[[paste0(name, "_hub_percentile")]], tolerance = 1e-11)))
    if (ref == "uniform") {
      stopifnot(isTRUE(all.equal(cells[shortlist == "discovery", midrank_percentile], row$uniform_discovery_percentile, tolerance = 1e-11)),
                isTRUE(all.equal(cells[shortlist == "original_degree", midrank_percentile], row$uniform_degree_percentile, tolerance = 1e-11)))
    }
  }
}
cat("PASS all 20,000 archived draw counts per full cohort and published random-set ranges and percentiles\n")

# Keep the archive's eligibility denominator and truth-gene chromosome order.
truth <- read_run("05_Comparator_lists/Gene_level_benchmark", "truth_set_membership.tsv")[in_integrated_candidates == 1L][order(gene_id)]
prior_recall <- read_run("05_Comparator_lists/Gene_level_benchmark", "recall_by_shortlist.tsv")
prior_recall_pair <- read_run("05_Comparator_lists/Gene_level_benchmark", "paired_recall.tsv")
stopifnot(nrow(truth) == 11L, uniqueN(truth$gene_id) == 11L, all(truth$truth_set == "CURATED"))
truth_incidence <- vapply(list_info$list_id, function(id) truth$gene_id %in% members[[id]], logical(nrow(truth)))
captured <- colSums(truth_incidence)
chr <- truth$chromosome
weights <- draw_blocks(chr)
draw_denom <- position_matrix(matrix(1L, nrow = nrow(truth), ncol = 1L), chr, weights)[1L, ]
truth_draws <- sweep(100 * position_matrix(truth_incidence, chr, weights), 2L, draw_denom, "/")
rownames(truth_draws) <- list_info$list_id
recall_point <- 100 * captured / nrow(truth)
recall <- rbindlist(lapply(seq_len(nrow(list_info)), function(i) {
  id <- list_info$list_id[i]
  bounds <- interval(truth_draws[id, ], uniqueN(chr))
  cbind(list_info[i], data.table(analysis_class = "exploratory", truth_set = "CURATED",
                                eligible_truth_genes = nrow(truth), captured = unname(captured[id]),
                                missed = nrow(truth) - unname(captured[id]),
                                recall_percent = unname(recall_point[id]), ci_low_percent = bounds[1L],
                                ci_high_percent = bounds[2L]))
}))
truth_results <- rbindlist(lapply(seq_len(nrow(list_info)), function(i) {
  cbind(list_info[i], truth[, .(truth_set, gene_id, symbol, chromosome, evidence_sources)],
        data.table(result = ifelse(truth_incidence[, i], "captured", "missed")))
}))
recall_pairs <- paired_estimates(meta_row("membership_only", "CURATED", "eligible_genes", "curated_recall"),
                                 "curated_recall", recall_point, truth_draws,
                                 rbind(frozen_contrasts[reference_id == "discovery"], revised_contrasts), uniqueN(chr))
compare(recall[membership_version == "frozen"], prior_recall, "shortlist",
        c("eligible_truth_genes", "captured", "missed", "recall_percent"))
compare(recall_pairs[test_membership == "frozen"], prior_recall_pair, c("test", "reference"),
        c("difference_pp", "ci_low_pp", "ci_high_pp", "contributing_chromosomes"))
cat("PASS all archived curated-recall rows and paired differences and updated lists scored on the same 11 genes\n")

score_columns <- c("lead_version", "cohort", "scope", "outcome", "half_window_bp", "criterion",
                   "reference_distribution", "shortlist", "membership_version")
standard_score <- function(rows, metric, estimate, low, high, numerator, denominator) {
  cbind(rows[, ..score_columns], data.table(
    metric = metric, estimate = rows[[estimate]], ci_low = rows[[low]], ci_high = rows[[high]],
    numerator = rows[[numerator]], denominator = rows[[denominator]]))
}
scores <- rbindlist(list(
  standard_score(cover, "coverage", "coverage_percent", "ci_low_coverage", "ci_high_coverage",
                 "represented_positive_loci", "positive_loci"),
  standard_score(cover, "positive_yield", "positive_yield_percent", "ci_low_yield", "ci_high_yield",
                 "represented_positive_loci", "represented_assessable_loci"),
  standard_score(lead_coverage, "coverage", "matched_locus_share_percent", "ci_low_coverage", "ci_high_coverage",
                 "represented_matched_loci", "matched_noncontrol_loci"),
  standard_score(lead_coverage, "positive_yield", "within_list_match_percent", "ci_low_yield", "ci_high_yield",
                 "represented_matched_loci", "represented_mapped_loci"),
  standard_score(index, "matched_lead_p_index", "matched_lead_p_index_percent", "ci_low_percent", "ci_high_percent",
                 "represented", "assessable_loci"),
  standard_score(random_scores, "random_percentile", "midrank_percentile", "ci_low_percentile", "ci_high_percentile",
                 "observed_covered", "positive_loci")
))
compare_versions <- function(rows, keys, fields) {
  old <- rows[lead_version == "frozen", c(keys, fields), with = FALSE]
  new <- rows[lead_version == "corrected", c(keys, fields), with = FALSE]
  stopifnot(!anyDuplicated(old[, ..keys]), !anyDuplicated(new[, ..keys]))
  joined <- merge(old, new, by = keys, suffixes = c("_archived", "_corrected"))
  stopifnot(nrow(joined) == nrow(old), nrow(old) == nrow(new))
  joined[, archived_baseline := fcase(
    half_window_bp == 250000L & outcome %in% c("regional", "random_set"), "reconstructed_250kb_region",
    outcome == "random_set" & scope == "shared_assessable", "reconstructed_on_shared_set",
    outcome == "exact_lead_coverage", "reconstructed_from_exact_leads",
    default = "archived_coordinates")]
  joined
}
score_keys <- c(setdiff(score_columns, "lead_version"), "metric")
score_comp <- compare_versions(scores[membership_version == "frozen"], score_keys,
                               c("estimate", "ci_low", "ci_high", "numerator", "denominator"))
contrast_keys <- c("cohort", "scope", "outcome", "half_window_bp", "criterion", "reference_distribution",
                   "metric", "test", "reference", "test_membership", "reference_membership")
contrast_comp <- compare_versions(paired[test_membership == "frozen" & reference_membership == "frozen"],
                                 contrast_keys, c("test_estimate", "reference_estimate", "difference_pp",
                                                  "ci_low_pp", "ci_high_pp", "valid_bootstrap_draws"))
zero_relation <- function(low, high) {
  fcase(!is.finite(low) | !is.finite(high), "undefined", high < 0, "below_zero",
        low > 0, "above_zero", default = "includes_zero")
}
contrast_comp[, `:=`(relation_archived = zero_relation(ci_low_pp_archived, ci_high_pp_archived),
                     relation_corrected = zero_relation(ci_low_pp_corrected, ci_high_pp_corrected))]
contrast_comp[, zero_relation_changed := relation_archived != relation_corrected]
changes <- contrast_comp[zero_relation_changed == TRUE]
stopifnot(nrow(cover) == 840L, nrow(lead_coverage) == 84L, nrow(index) == 84L, nrow(random_scores) == 336L,
          all(paired[metric == "coverage", both + test_only + reference_only + neither == positive_loci]))
all_pairs <- rbindlist(list(paired, recall_pairs), fill = TRUE)
files <- list(
  coverage_by_shortlist = cover, matched_lead_p_index = index, lead_coverage = lead_coverage,
  random_set_percentiles = random_scores, curated_recall = recall, curated_gene_results = truth_results,
  paired_contrasts = all_pairs, archived_corrected_scores = score_comp, archived_corrected_contrasts = contrast_comp,
  interval_zero_changes = changes
)
for (name in names(files)) fwrite(files[[name]], file.path(out, paste0(name, ".tsv")), sep = "\t", na = "NA")
cat("PASS", nrow(all_pairs), "paired rows,", nrow(contrast_comp), "aligned archived/corrected contrasts and",
    nrow(changes), "zero-relation changes\n")
