# Score the comparator lists with the main locus scorer.
library(data.table)
setDTthreads(1L)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, file.exists(file.path(args[1L], "archived_replay_gate.json")),
          dir.exists(args[2L]))
out <- args[2L]
inputs <- "03_Results/Step_outputs/06_Sensitivity_analyses/Lead_selection/run_002"
analysis23 <- "03_Results/Step_outputs/05_Comparator_lists/STRING_variants_and_L2G"
analysis_class_a24 <- "exploratory, post hoc"

# Load the canonical definitions, frozen membership setup and eligibility checks.
archive <- parse("02_Methods/04_Coronary_evidence/score_corrected_windows.R")
assignment <- function(expr) {
  if (is.call(expr) && identical(expr[[1L]], quote(`<-`)) && is.symbol(expr[[2L]])) {
    return(as.character(expr[[2L]]))
  }
  ""
}
assigned <- vapply(archive, assignment, character(1))
index <- function(name) {
  at <- which(assigned == name)
  stopifnot(length(at) == 1L)
  at
}
for (expr in archive[seq.int(index("read_run"), index("revised_links") - 1L)]) eval(expr)
for (expr in archive[seq.int(index("outcomes"), index("random_contexts") - 1L)]) {
  if (!(is.call(expr) && identical(expr[[1L]], quote(fwrite)))) eval(expr)
}
for (name in c("frozen_contrasts", "meta_row", "list_incidence", "position_matrix",
               "point_estimates", "paired_estimates", "score_binary")) eval(archive[[index(name)]])

string_members <- fread(file.path(analysis23, "run_003", "string_shortlist_membership.tsv"))
string_links <- fread(file.path(analysis23, "run_003", "string_shortlist_locus_assignments.tsv"))
l2g <- fread(file.path(analysis23, "run_004", "l2g52_membership.tsv"))
extra <- c("L2G52", "NOTEXT_HUB52", "EXPONLY_HUB52")
member_table <- rbind(string_members[, .(shortlist, gene)], l2g[, .(shortlist, gene)])
link_table <- rbind(string_links[, .(shortlist, gene, locus)], l2g[, .(shortlist, gene, locus)])
stopifnot(setequal(member_table$shortlist, extra), nrow(member_table) == 156L, uniqueN(member_table) == 156L,
          all(link_table$locus %in% outcomes$locus), all(member_table[, .N, by = shortlist]$N == 52L),
          nrow(l2g) == 52L, uniqueN(l2g$locus) == 52L)
for (id in extra) {
  members[[id]] <- member_table[shortlist == id, gene]
  represented[[id]] <- unique(link_table[shortlist == id, locus])
  stopifnot(setequal(members[[id]], link_table[shortlist == id, gene]))
}
list_info <- data.table(list_id = c(methods, extra), shortlist = c(methods, extra),
                        membership_version = rep(c("frozen", "frozen_post_hoc"), c(9L, 3L)),
                        list_size = 52L)
extra_specs <- data.table(
  test_id = rep(extra, c(3L, 2L, 2L)),
  reference_id = c("discovery", "original_hub", "TOP52_LOCI", "original_hub", "discovery",
                   "original_hub", "discovery")
)
specs <- rbind(frozen_contrasts, extra_specs)
scores <- archived_pairs <- new_pairs <- list()

score_context <- function(data, positive, meta, excluded_for_fit = NA_integer_) {
  fit <- score_binary(data, positive, list_info, meta, specs)
  score <- fit$scores[, excluded_for_fit := excluded_for_fit]
  existing <- fit$pairs[test_membership == "frozen"]
  added <- fit$pairs[test_membership == "frozen_post_hoc"]
  test_row <- match(added$test, score$list_id)
  ref_row <- match(added$reference, score$list_id)
  added[, ":="(
    assessable_loci = nrow(data), positive_loci = sum(positive),
    test_covered = score$represented_positive_loci[test_row],
    reference_covered = score$represented_positive_loci[ref_row],
    test_represented = score$represented_assessable_loci[test_row],
    reference_represented = score$represented_assessable_loci[ref_row]
  )]
  added[, ":="(
    test_denominator = fifelse(metric == "coverage", positive_loci, test_represented),
    reference_denominator = fifelse(metric == "coverage", positive_loci, reference_represented),
    interval_relation = fcase(
      !is.finite(ci_low_pp) | !is.finite(ci_high_pp), "unavailable",
      ci_high_pp < 0, "below_zero",
      ci_low_pp > 0, "above_zero",
      default = "contains_zero"
    )
  )]
  list(score = score, original = existing, added = added)
}

for (label in cohorts) {
  for (scope in names(scopes)) {
    mapped <- outcomes[lead_version == "corrected" & cohort == label & half_window_bp == 500000L & control == ""]
    eligible <- mapped[get(scopes[[scope]]) == 1L]
    fit_flag <- if (scope == "all_assessable") "coloc_full_eligible" else "coloc_shared_eligible"
    passing <- mapped[get(fit_flag) == TRUE]
    expected <- if (scope == "shared_assessable") 261L else if (label == "PheWeb 411.4") 266L else 263L
    stopifnot(nrow(eligible) == expected)
    eligible_sets <- list(
      score_context(eligible, eligible$regional_positive == 1L,
                    meta_row("corrected", label, scope, "regional", 500000L, "p_below_5e-8")),
      score_context(eligible, eligible$positive_nominal == 1L,
                    meta_row("corrected", label, scope, "sign_concordance", criterion = "nominal")),
      score_context(eligible, eligible$positive_bonferroni_266 == 1L,
                    meta_row("corrected", label, scope, "sign_concordance", criterion = "bonferroni_266")),
      score_context(passing, passing$primary_PP.H4 >= .80,
                    meta_row("corrected", label, scope, "coloc", 500000L, "primary"),
                    nrow(eligible) - nrow(passing)),
      score_context(passing, passing$primary_PP.H4 >= .80 & passing$positive_nominal == 1L,
                    meta_row("corrected", label, scope, "concordant_coloc", 500000L, "primary"),
                    nrow(eligible) - nrow(passing))
    )
    scores <- c(scores, lapply(eligible_sets, "[[", "score"))
    archived_pairs <- c(archived_pairs, lapply(eligible_sets, "[[", "original"))
    new_pairs <- c(new_pairs, lapply(eligible_sets, "[[", "added"))
  }
}

verify_serialised <- function(x, filename, keys) {
  scratch <- tempfile("a24_serialise_", fileext = ".tsv")
  on.exit(unlink(scratch))
  fwrite(x, scratch, sep = "\t", na = "NA")
  # Read stored fields as written. An all-blank key in a slice otherwise becomes a logical column.
  observed <- fread(scratch, colClasses = "character")
  reference <- fread(file.path(inputs, filename), colClasses = "character")
  stopifnot(uniqueN(observed, by = keys) == nrow(observed), all(names(observed) %in% names(reference)))
  observed <- setorderv(observed, keys)
  archive_rows <- reference[observed[, ..keys], on = keys, nomatch = 0L]
  stopifnot(nrow(archive_rows) == nrow(observed))
  setcolorder(archive_rows, c(names(observed), setdiff(names(archive_rows), names(observed))))
  discrepancies <- names(observed)[!vapply(names(observed), function(column) {
    identical(observed[[column]], archive_rows[[column]])
  }, logical(1L))]
  if (length(discrepancies)) {
    for (column in discrepancies) {
      a <- observed[[column]]
      b <- archive_rows[[column]]
      bad <- which(is.na(a) != is.na(b) | (!is.na(a) & !is.na(b) & a != b))
      cat("Archived comparison mismatch", column, "observed", typeof(a), "reference", typeof(b),
          "first differences", paste(head(a[bad], 3L), collapse = ","),
          "versus", paste(head(b[bad], 3L), collapse = ","), "\n")
    }
    stop("Combined scoring output did not reproduce the archived rows")
  }
  cat("PASS combined scorer retains", nrow(observed), "exact frozen rows of", filename, "\n")
}

coverage <- rbindlist(scores, fill = TRUE)
paired_out <- rbindlist(new_pairs, fill = TRUE)
key <- c("lead_version", "cohort", "scope", "outcome", "half_window_bp", "criterion", "reference_distribution")
verify_serialised(coverage[membership_version == "frozen"], "coverage_by_shortlist.tsv", c(key, "list_id"))
verify_serialised(rbindlist(archived_pairs, fill = TRUE), "paired_contrasts.tsv",
                  c(key, "metric", "test", "reference"))
stopifnot(nrow(coverage) == 240L, nrow(paired_out) == 280L)

# Replay the canonical Analysis 18 truth-incidence calculations with the new memberships.
for (expr in archive[seq.int(index("truth"), index("recall_pairs") - 1L)]) eval(expr)
verify_serialised(recall[membership_version == "frozen"], "curated_recall.tsv", "list_id")
verify_serialised(truth_results[membership_version == "frozen"], "curated_gene_results.tsv", c("list_id", "gene_id"))
recall[, training_evidence_flag := fifelse(shortlist == "L2G52", "training_evidence_overlap_possible", "")]
truth_results[, training_evidence_flag := fifelse(shortlist == "L2G52", "training_evidence_overlap_possible", "")]

control <- outcomes[lead_version == "corrected" & half_window_bp == 500000L & control != "",
                    .(cohort, locus, control, lead_rsid, lead_key, exact_usable_lead, minimum_coronary_p,
                      regional_positive, coronary_anchor_p, coronary_log_or_ldl_raising,
                      positive_nominal, positive_bonferroni_266, primary_PP.H4, fit_ok)]
stopifnot(nrow(control) == 4L, setequal(control$locus, c("L007", "L076")))
control_rows <- rbindlist(lapply(list_info$list_id, function(id) {
  x <- copy(control)
  x[, ":="(shortlist = id, represented = locus %in% represented[[id]],
           coloc_positive = fifelse(fit_ok, primary_PP.H4 >= .80, NA),
           concordant_coloc_positive = fifelse(fit_ok, primary_PP.H4 >= .80 & positive_nominal == 1L, NA))]
  x
}))

files <- list(coverage_by_shortlist = coverage, paired_contrasts = paired_out,
              curated_recall = recall, curated_gene_results = truth_results,
              control_representation = control_rows)
for (name in names(files)) {
  files[[name]][, analysis_class := analysis_class_a24]
  target <- file.path(out, paste0(name, ".tsv"))
  stopifnot(!file.exists(target))
  fwrite(files[[name]], target, sep = "\t", na = "NA")
}
