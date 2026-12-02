# Score locus coverage, paired contrasts and random references for each gene list.
library(data.table)
setDTthreads(1L)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L, all(dir.exists(args)))
freeze <- args[1L]
inputs <- args[2L]
out <- args[3L]

load_definitions <- function(path, wanted) {
  definitions <- Filter(function(e) {
    is.call(e) && identical(e[[1L]], quote(`<-`)) && is.symbol(e[[2L]]) &&
      as.character(e[[2L]]) %in% wanted
  }, as.list(parse(path)))
  stopifnot(length(definitions) == length(wanted))
  for (e in definitions) eval(e, envir = .GlobalEnv)
}
load_definitions("02_Methods/06_Sensitivity_analyses/score_lead_selection_sensitivity.R", c("interval", "draw_blocks"))
load_definitions("02_Methods/04_Coronary_evidence/score_corrected_windows.R",
                 c("meta_row", "list_incidence", "position_matrix", "point_estimates",
                   "paired_estimates", "score_binary", "score_index"))
load_definitions("02_Methods/08_Final_analysis/score_exact_paired_coverage.R", c("wilson", "newcombe_10", "mcnemar_exact"))
source("02_Methods/04_Coronary_evidence/score_corrected_window_random_sets.R")

write_result <- function(table, name) {
  path <- file.path(out, paste0(name, ".tsv"))
  stopifnot(!file.exists(path))
  fwrite(table, path, sep = "\t", na = "NA")
}
meta <- function(cohort, scope, outcome, width, criterion) {
  m <- meta_row("standardised", cohort, scope, outcome, width, criterion)
  m[, analysis_class := "secondary exploratory"]
  if (cohort == "PheWeb 411.4" && scope == "all_assessable" &&
      outcome == "regional" && width == 500000L) m[, analysis_class := "primary outcome"]
  m
}
relation_to_zero <- function(lower, upper) {
  fcase(!is.finite(lower) | !is.finite(upper), "unavailable",
        upper < 0, "below_zero", lower > 0, "above_zero", default = "contains_zero")
}

lists <- fread(file.path(freeze, "lists.tsv"))
represented <- split(lists$locus, lists$shortlist)
represented <- lapply(represented, unique)
sizes <- lists[, .(list_size = uniqueN(gene)), by = shortlist]
list_info <- copy(sizes)[, `:=`(list_id = shortlist, membership_version = "standardised")]
setcolorder(list_info, c("list_id", "shortlist", "membership_version", "list_size"))
stopifnot(nrow(list_info) == 18L, list_info[list_id == "HUBS", list_size] == 53L,
          list_info[list_id == "UNION", list_size] == 98L, !anyNA(lists$locus))
hub_reference <- c("HUBS", "DISCOVERY", "TOP_LOCI")
specs <- unique(rbindlist(list(
  data.table(test_id = setdiff(list_info$list_id, "DISCOVERY"), reference_id = "DISCOVERY"),
  data.table(test_id = "HUBS", reference_id = c("TOP_LOCI", "DEGREE")),
  CJ(test_id = c("L2G", "NOTEXT_HUBS", "EXPONLY_HUBS", "LOCUS_HUBS"), reference_id = hub_reference),
  data.table(test_id = "UNION", reference_id = c("DISCOVERY_U", "HUBS_U", "TOP_LOCI_U")),
  CJ(test_id = c("EXPANDED_HUBS", "DUAL_HUBS", "MAGMA_HUBS", "SPREDIXCAN_HUBS", "EXPANDED_DEGREE"),
     reference_id = c("HUBS", "DISCOVERY"))
)))
primary_spec <- data.table(test_id = "HUBS", reference_id = "DISCOVERY")
stopifnot(nrow(specs) == 35L)

outcomes <- fread(file.path(inputs, "locus_outcomes.tsv"))
setorder(outcomes, cohort, half_window_bp, locus)
outcomes[, control := fcoalesce(as.character(control), "")]
outcomes[, fit_ok := primary_fit_status == "ok" & p12_sensitivity_fit_status == "ok"]
outcomes[, coloc_full_eligible := full_eligible == 1L & fit_ok]
outcomes[, coloc_shared_eligible := shared_eligible == 1L & all(fit_ok), by = .(half_window_bp, locus)]
outcomes[, shared_lead := all(exact_usable_lead == 1L), by = .(half_window_bp, locus)]
stopifnot(nrow(outcomes) == 1092L, uniqueN(outcomes, by = c("cohort", "half_window_bp", "locus")) == 1092L,
          all(outcomes$full_eligible == (outcomes$exact_usable_lead == 1L & outcomes$control == "")),
          all(outcomes$shared_eligible == (outcomes$shared_lead & outcomes$control == "")),
          all(outcomes$positive_adjusted <= outcomes$positive_nominal),
          all(outcomes[fit_ok == TRUE, is.finite(primary_PP.H4) & is.finite(p12_sensitivity_PP.H4)]))
adjusted_n <- outcomes[cohort == "PheWeb 411.4" & half_window_bp == 500000L, sum(full_eligible)]
stopifnot(adjusted_n > 0,
          all(outcomes$positive_nominal == as.integer(outcomes$exact_usable_lead == 1L &
            !is.na(outcomes$coronary_log_or_ldl_raising) & outcomes$coronary_log_or_ldl_raising > 0 &
            !is.na(outcomes$coronary_anchor_p) & outcomes$coronary_anchor_p < .05)),
          all(outcomes$positive_adjusted == as.integer(outcomes$exact_usable_lead == 1L &
            !is.na(outcomes$coronary_log_or_ldl_raising) & outcomes$coronary_log_or_ldl_raising > 0 &
            !is.na(outcomes$coronary_anchor_p) & outcomes$coronary_anchor_p < .05 / adjusted_n)))
universe <- sort(unique(outcomes[control == "", locus]))
stopifnot(length(universe) == 271L)

links <- fread(file.path(freeze, "locus_gene_assignments.tsv"))
centrality <- fread(file.path(freeze, "network_centrality.tsv"))[pool == "positional"]
pool <- random_pools(merge(unique(links[, .(gene)]), centrality[, .(gene, degree)], by = "gene", all.x = TRUE),
                     links, universe)
reference_contexts <- list()
hub_ids <- unique(lists[shortlist == "HUBS", gene])
for (reference in c("uniform", "exact_matched")) {
  conn <- gzfile(file.path(freeze, paste0("random_", reference, ".tsv.gz")), "rt")
  saved <- as.data.table(read.delim(conn, stringsAsFactors = FALSE))
  close(conn)
  setorder(saved, draw)
  genes <- strsplit(saved$gene_ids, ",", fixed = TRUE)
  N <- length(hub_ids)
  stopifnot(identical(saved$draw, seq_len(10000L)), all(lengths(genes) == N),
            all(saved$genes_per_draw == N))
  ids <- matrix(match(unlist(genes, use.names = FALSE), pool$genes), nrow = N)
  stopifnot(!anyNA(ids),
            identical(as.integer(colSums(matrix(pool$genes[ids] %in% hub_ids, nrow = N))), saved$hub_overlap))
  reference_contexts[[paste("standardised", N, reference)]] <-
    random_reference(ids, pool, hub_ids, links, universe, reference, "standardised")
}
ref_meta <- rbindlist(lapply(reference_contexts, "[[", "metadata"))
stopifnot(ref_meta[reference == "exact_matched", median_overlap] == 39)

coverage_for <- function(x, positive, m, excluded) {
  z <- score_binary(x, positive, list_info, m, specs)
  s <- z$scores[, excluded_for_fit := excluded]
  p <- z$pairs
  t <- match(p$test, s$list_id)
  r <- match(p$reference, s$list_id)
  p[, `:=`(assessable_loci = nrow(x), positive_loci = sum(positive),
           test_covered = s$represented_positive_loci[t], reference_covered = s$represented_positive_loci[r],
           test_represented = s$represented_assessable_loci[t], reference_represented = s$represented_assessable_loci[r])]
  p[, `:=`(test_denominator = fifelse(metric == "coverage", positive_loci, test_represented),
           reference_denominator = fifelse(metric == "coverage", positive_loci, reference_represented),
           interval_relation = relation_to_zero(ci_low_pp, ci_high_pp),
           analysis_class = fifelse(analysis_class == "primary outcome" & metric == "coverage" &
             test == "HUBS" & reference == "DISCOVERY", "primary", "secondary exploratory"))]
  ov <- copy(x[positive, .(locus, lead_rsid, lead_key, coronary_anchor_p, coronary_log_or_ldl_raising,
                           opposite_coronary_direction, positive_nominal, primary_PP.H4)])
  ov[, `:=`(hubs = locus %in% represented$HUBS, discovery = locus %in% represented$DISCOVERY)]
  ov[, group := fcase(hubs & discovery, "both", hubs, "hubs_only", discovery, "discovery_only",
                     default = "neither")]
  detail <- cbind(m[rep(1L, nrow(ov))], ov)
  stopifnot(sum(ov$hubs) == s[list_id == "HUBS", represented_positive_loci],
            sum(ov$discovery) == s[list_id == "DISCOVERY", represented_positive_loci])
  list(scores = s, pairs = p, overlap = detail, observed = z$observed)
}

stats <- index_scores <- index_pairs <- random_scores <- list()
for (label in c("PheWeb 411.4", "FinnGen R13")) {
  for (scope in c("all_assessable", "shared_assessable")) {
    full <- scope == "all_assessable"
    eligibility <- if (full) "full_eligible" else "shared_eligible"
    fit_eligibility <- if (full) "coloc_full_eligible" else "coloc_shared_eligible"
    wide <- outcomes[cohort == label & half_window_bp == 500000L & get(eligibility) == 1L]
    m <- meta(label, scope, "matched_lead_p_index", 500000L, "exact_normalised_lead")
    ind <- score_index(wide, list_info, m, primary_spec)
    index_scores[[length(index_scores) + 1L]] <- ind$scores
    index_pairs[[length(index_pairs) + 1L]] <- ind$pairs
    for (endpoint in c("regional", "sign_nominal", "sign_adjusted")) {
      field <- c(regional = "regional_positive", sign_nominal = "positive_nominal",
                 sign_adjusted = "positive_adjusted")[[endpoint]]
      criterion <- c(regional = "P < 5e-8", sign_nominal = "P < 0.05",
                     sign_adjusted = paste0("P < 0.05/", adjusted_n))[[endpoint]]
      m <- meta(label, scope, endpoint, 500000L, criterion)
      z <- coverage_for(wide, wide[[field]] == 1L, m, 0L)
      stats[[length(stats) + 1L]] <- z
      if (endpoint == "regional") {
        random_meta <- meta(label, scope, "regional_random_reference", 500000L, "P < 5e-8")
        random_scores[[length(random_scores) + 1L]] <- score_random_references(
          wide, wide[[field]] == 1L, z$observed[, "HUBS", drop = FALSE],
          list_info[list_id == "HUBS"], random_meta, reference_contexts, primary_spec[0])$scores
      }
    }
    for (width in c(500000L, 250000L)) {
      x <- outcomes[cohort == label & half_window_bp == width & get(fit_eligibility) == TRUE]
      excluded <- nrow(wide) - nrow(x)
      for (endpoint in c("coloc", "concordant_coloc")) {
        positive <- x$primary_PP.H4 >= .80
        if (endpoint == "concordant_coloc") positive <- positive & x$positive_nominal == 1L
        m <- meta(label, scope, endpoint, width, "primary p12, both priors valid")
        stats[[length(stats) + 1L]] <- coverage_for(x, positive, m, excluded)
      }
    }
  }
}

scores <- rbindlist(lapply(stats, "[[", "scores"))
pairs <- rbindlist(lapply(stats, "[[", "pairs"))
overlap <- rbindlist(lapply(stats, "[[", "overlap"))
random <- rbindlist(random_scores)
random[ref_meta, median_genes_shared_with_hubs := i.median_overlap, on = .(reference_distribution = reference)]
random[scores[shortlist == "HUBS" & outcome == "regional"],
       regional_coverage_count := i.represented_positive_loci, on = .(cohort, scope)]
stopifnot(nrow(scores) == 504L, nrow(pairs) == 1960L, nrow(random) == 8L,
          all(random$observed_covered == random$regional_coverage_count),
          all(pairs[metric == "coverage", both + test_only + reference_only + neither == positive_loci]),
          all(pairs[metric == "coverage", both + test_only == test_covered & both + reference_only == reference_covered]),
          all(pairs$test_denominator <= pairs$assessable_loci),
          all(pairs$reference_denominator <= pairs$assessable_loci),
          all(scores$represented_positive_loci <= pmin(scores$represented_assessable_loci, scores$positive_loci)))

primary <- pairs[analysis_class == "primary"]
stopifnot(nrow(primary) == 1L)
newcombe <- primary[, 100 * newcombe_10(both, test_only, reference_only, neither)]
primary[, `:=`(exact_mcnemar_p = mcnemar_exact(test_only, reference_only), newcombe_10_ci_low_pp = newcombe[1L],
              newcombe_10_ci_high_pp = newcombe[2L], bootstrap_draws_requested = 2000L,
              bootstrap_seed = 43042L, bootstrap_interval_type = 7L)]
write_result(primary, "primary_paired_test")
write_result(scores, "coverage_by_list")
write_result(pairs, "paired_contrasts")
write_result(overlap, "hub_discovery_positive_locus_overlap")
write_result(overlap[opposite_coronary_direction == 1L], "opposite_direction_positive_loci")
write_result(rbindlist(index_scores), "matched_lead_p_index")
write_result(rbindlist(index_pairs), "matched_lead_p_index_contrast")
write_result(random, "random_reference_coverage")
write_result(ref_meta, "random_reference_metadata")

diagnostic <- rbindlist(lapply(c("primary", "p12_sensitivity"), function(prior) {
  d <- outcomes[control == "" & fit_ok == TRUE]
  d[, `:=`(p1 = get(paste0(prior, "_p1_effective")),
           p2 = get(paste0(prior, "_p2_effective")),
           p12 = get(paste0(prior, "_p12_effective")),
           H3 = get(paste0(prior, "_PP.H3")), H4 = get(paste0(prior, "_PP.H4")))]
  d[, prior_label := prior]
  d[, adjusted := p1 != get(paste0(prior, "_p1_input")) |
      p2 != get(paste0(prior, "_p2_input")) | p12 != get(paste0(prior, "_p12_input"))]
  d[, .(fit_windows = .N, assessable_fit_windows = sum(full_eligible),
         prior_adjusted_windows = sum(adjusted),
         min_p1_adjusted = if (any(adjusted)) min(p1[adjusted]) else NA_real_,
         max_p1_adjusted = if (any(adjusted)) max(p1[adjusted]) else NA_real_,
         coloc_positive_assessable = sum(full_eligible == 1L & H4 >= .80),
         coloc_positives_inside_adjusted_windows = sum(full_eligible == 1L & adjusted & H4 >= .80),
         coloc_positive_no_regional_hit = sum(full_eligible == 1L & H4 >= .80 & regional_positive == 0L),
         regional_positive_below_H4 = sum(full_eligible == 1L & regional_positive == 1L & H4 < .80),
         regional_positive_below_H4_with_H3_gt_0.5 = sum(full_eligible == 1L &
           regional_positive == 1L & H4 < .80 & H3 > .5)),
    by = .(cohort, half_window_bp, prior = prior_label)]
}))
write_result(diagnostic, "coloc_prior_and_H3_diagnostics")

both <- outcomes[coloc_shared_eligible == TRUE]
both[, positive := primary_PP.H4 >= .80]
joint <- both[, .(positive_either = any(positive), positive_both = all(positive)), by = .(half_window_bp, locus)]
agreement <- joint[, .(shared_assessable_valid_fits = .N, positive_either = sum(positive_either),
                        positive_both = sum(positive_both)), by = half_window_bp]
replicated <- merge(both, joint[half_window_bp == 500000L & positive_both == TRUE],
                    by = c("half_window_bp", "locus"))
setorder(replicated, locus, cohort)
write_result(agreement, "coloc_shared_cohort_agreement")
write_result(replicated, "shared_coloc_positive_loci")
write_result(outcomes[half_window_bp == 500000L, .(mapped = .N, full_assessable = sum(full_eligible),
                shared_assessable = sum(shared_eligible), adjusted_sign_denominator = adjusted_n,
                adjusted_sign_threshold = .05 / adjusted_n), by = cohort], "assessability_by_cohort")
cat("PASS counts across 504 list rows and 1,960 pair rows. Each context used the same blocks across lists.\n")
