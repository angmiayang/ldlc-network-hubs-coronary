# Build equal-sized candidate lists and score them on the coronary windows.
source("02_Methods/03_Networks_and_hubs/compare_rankings.R")

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, args[[1L]] %in% c("rank", "score"))
mode <- args[[1L]]
out <- args[[2L]]
original <- "03_Results/Step_outputs/02_LDL_loci_and_candidate_genes/Candidate_genes/run_001"
integrated <- "03_Results/Step_outputs/03_Networks_and_hubs/Integrated_hubs/run_002"
prior_comp <- "03_Results/Step_outputs/05_Comparator_lists/Hub_coverage_comparators/run_001"
cohort_dir <- "03_Results/Step_outputs/04_Coronary_evidence/FinnGen_regional_benchmark/run_001"
seal <- file.path(out, "shortlist_freeze.json")
links <- fread(file.path(out, "gene_locus_assignments.tsv"))

rank_shortlists <- function() {
  stopifnot(!file.exists(seal))
  genes <- fread(file.path(out, "nomination_genes.tsv"))
  edges <- fread(file.path(out, "nomination_edges.tsv"))
  qc <- fread(file.path(out, "graph_qc.tsv"))
  lists <- list()
  for (group in qc$nomination_set) {
    candidates <- genes[nomination_set == group]
    graph <- edges[nomination_set == group]
    expected <- qc[nomination_set == group]
    ranks <- network_ranks(candidates$gene, graph)$centrality
    stopifnot(nrow(candidates) == expected$eligible_genes, nrow(graph) == expected$string_edges,
              nrow(ranks) == expected$connected_genes, nrow(ranks) >= 52L,
              !anyDuplicated(ranks$gene), sum(ranks$degree) == 2L * nrow(graph))
    for (field in c("degree", "betweenness", "closeness")) {
      ordered <- order(-ranks[[field]], ranks$gene)
      ranks[ordered, (paste0(field, "_rank")) := seq_along(ordered)]
    }
    ranks[, worst_rank := pmax(degree_rank, betweenness_rank, closeness_rank)]
    ranks[, rank_sum := degree_rank + betweenness_rank + closeness_rank]
    ranks <- merge(ranks, candidates, by = "gene", all.x = TRUE, sort = FALSE)
    stopifnot(!anyNA(ranks$symbol))
    setorder(ranks, worst_rank, rank_sum, gene)
    hub_id <- paste0(group, "_hub")
    lists[[hub_id]] <- ranks[seq_len(52L)][, `:=`(shortlist = hub_id, rule = "three_centralities", shortlist_rank = .I)]
    if (group %in% c("original", "expanded")) {
      degree_id <- paste0(group, "_degree")
      lists[[degree_id]] <- ranks[order(degree_rank)][seq_len(52L)][,
        `:=`(shortlist = degree_id, rule = "degree", shortlist_rank = .I)]
    }
  }
  shortlists <- rbindlist(lists)
  stopifnot(setequal(lists$original_hub$gene, fread(file.path(original, "hub_shortlist.tsv"))$gene),
            identical(lists$expanded_hub$gene, fread(file.path(integrated, "expanded_hub_shortlist.tsv"))$gene),
            identical(lists$original_degree$gene, fread(file.path(prior_comp, "degree_only_shortlist.tsv"))$gene))
  setcolorder(shortlists, c("shortlist", "nomination_set", "rule", "shortlist_rank", "gene", "symbol"))
  # Count distinct loci across the entire shortlist, including the reserved controls.
  structure <- shortlists[, {
    selected <- gene
    .(genes_per_shortlist = .N, newly_eligible = sum(original_positional == 0L),
      overlap_original_hub = sum(selected %in% lists$original_hub$gene),
      nominated_loci = uniqueN(links[gene %in% selected, locus]))
  }, by = .(shortlist, nomination_set, rule)]
  structure <- merge(structure, qc, by = "nomination_set", sort = FALSE)
  stopifnot(all(structure$genes_per_shortlist == 52L), nrow(structure) == 7L)
  save_table(shortlists, file.path(out, "shortlists.tsv"))
  save_table(structure, file.path(out, "shortlist_structure.tsv"))
  print(structure)
  cat("PASS: recovered both frozen hub lists and the original degree-only ranks.\n")
}

paired_interval <- function(chromosome, delta) {
  blocks <- data.table(chromosome, delta)[, .(loci = .N, difference = sum(delta)), by = chromosome]
  if (nrow(blocks) < 2L) return(c(NA_real_, NA_real_))
  set.seed(43042L)
  values <- replicate(2000L, {
    indices <- sample.int(nrow(blocks), replace = TRUE)
    100 * sum(blocks$difference[indices]) / sum(blocks$loci[indices])
  })
  as.numeric(quantile(values, c(.025, .975)))
}

score_shortlists <- function() {
  stopifnot(file.exists(seal), file.exists(file.path(out, "verified_outcomes.json")),
            !file.exists(file.path(out, "paired_coverage.tsv")))
  shortlists <- fread(file.path(out, "shortlists.tsv"))
  joint <- fread(file.path(cohort_dir, "cross_cohort_locus_status.tsv"))
  windows <- fread(file.path(original, "locus_windows.tsv"))
  expected <- fread(file.path(integrated, "integrated_cohort_comparison.tsv"))
  prior <- fread(file.path(prior_comp, "coverage_comparisons.tsv"))
  assessment <- c("PheWeb 411.4" = "pheweb_assessment", "FinnGen R13" = "finngen_assessment")
  p_columns <- c("PheWeb 411.4" = "pheweb_minimum_p", "FinnGen R13" = "finngen_minimum_p")
  assessable <- c("coronary_positive", "coronary_no_genomewide_hit")
  stopifnot(nrow(joint) == 274L, !anyDuplicated(joint$locus), setequal(joint$locus, windows$locus),
            identical(joint$lead_key, windows$lead_key[match(joint$locus, windows$locus)]),
            identical(joint$shared_assessable,
                      joint$pheweb_assessment %in% assessable & joint$finngen_assessment %in% assessable),
            sum(joint$shared_assessable) == 260L)
  for (cohort_name in names(assessment)) {
    status <- joint[[assessment[[cohort_name]]]]
    p <- joint[[p_columns[[cohort_name]]]]
    stopifnot(all(is.finite(p[status %in% assessable])), all(p[status == "coronary_positive"] < 5e-8),
              all(p[status == "coronary_no_genomewide_hit"] >= 5e-8))
  }
  control <- joint[pheweb_assessment == "reserved_control" | finngen_assessment == "reserved_control"]
  stopifnot(nrow(control) == 2L, setequal(control$control, c("PCSK9", "HMGCR")),
            all(control$pheweb_assessment == "reserved_control" & control$finngen_assessment == "reserved_control"))
  membership <- merge(shortlists[, .(shortlist, gene)], unique(links[, .(gene, locus, symbol)]),
                      by = "gene", allow.cartesian = TRUE)
  symbols <- membership[, .(nominated_genes = paste(sort(unique(symbol)), collapse = ",")), by = .(shortlist, locus)]
  methods <- unique(shortlists$shortlist)
  covered <- lapply(setNames(methods, methods), function(id) joint$locus %in% symbols[shortlist == id, locus])
  stopifnot(identical(covered$original_hub, joint$represented_hub))
  symbol_at <- function(id, loci) {
    matched <- symbols[shortlist == id]
    answer <- matched$nominated_genes[match(loci, matched$locus)]
    answer[is.na(answer)] <- ""
    answer
  }

  intermediate <- c("both_hub", "magma_hub", "spredixcan_hub")
  contrasts <- rbindlist(list(
    data.table(analysis = "14A", test = c(intermediate, "expanded_hub"), reference = "original_hub"),
    data.table(analysis = "14A", test = intermediate, reference = "expanded_hub"),
    data.table(analysis = "14B", test = c("original_degree", "expanded_degree", "expanded_degree"),
               reference = c("original_hub", "expanded_hub", "original_degree"))
  ))
  contrasts[, contrast := paste(test, "vs", reference, sep = "_")]
  totals <- pairs <- changes <- list()
  for (label in names(assessment)) {
    status <- joint[[assessment[[label]]]]
    for (scope_name in c("all_assessable", "shared_assessable")) {
      eligible <- status %in% assessable
      if (scope_name == "shared_assessable") eligible <- eligible & joint$shared_assessable
      positive <- eligible & status == "coronary_positive"
      n <- sum(positive)
      benchmark <- expected[cohort == label & scope == scope_name]
      stopifnot(nrow(benchmark) == 1L, n == benchmark$coronary_positive_loci,
                sum(eligible) == benchmark$assessable_loci,
                sum(covered$original_hub & positive) == benchmark$original_covered,
                sum(covered$expanded_hub & positive) == benchmark$expanded_covered)
      if (scope_name == "all_assessable") {
        stopifnot(sum(covered$original_degree & positive) == prior[cohort == label, degree_represented])
      }
      for (id in methods) {
        represented <- sum(covered[[id]] & positive)
        totals[[length(totals) + 1L]] <- data.table(cohort = label, scope = scope_name, shortlist = id,
          assessable_loci = sum(eligible), covered_assessable = sum(covered[[id]] & eligible),
          coronary_positive_loci = n, covered_positive = represented, coverage_percent = 100 * represented / n)
      }
      for (i in seq_len(nrow(contrasts))) {
        comparison <- contrasts[i]
        test <- covered[[comparison$test]][positive]
        ref <- covered[[comparison$reference]][positive]
        delta <- as.integer(test) - as.integer(ref)
        interval <- paired_interval(joint$chrom38[positive], delta)
        if (comparison$test == "expanded_hub" && comparison$reference == "original_hub") {
          stopifnot(isTRUE(all.equal(interval, c(benchmark$ci_low_pp, benchmark$ci_high_pp), tolerance = 1e-10)))
        }
        pairs[[length(pairs) + 1L]] <- cbind(comparison,
          data.table(cohort = label, scope = scope_name, assessable_loci = sum(eligible), coronary_positive_loci = n,
                     reference_covered = sum(ref), test_covered = sum(test), both_count = sum(ref & test),
                     gained_count = sum(delta == 1L), lost_count = sum(delta == -1L), neither_count = sum(!ref & !test),
                     difference_pp = 100 * sum(delta) / n, ci_low_pp = interval[1L], ci_high_pp = interval[2L],
                     chromosomes = uniqueN(joint$chrom38[positive])))
        if (scope_name == "all_assessable") {
          reported <- joint[positive, .(locus, chrom38, lead_key, shared_assessable)]
          reported[, `:=`(cohort = label, regional_p = joint[[p_columns[[label]]]][positive],
                         analysis = comparison$analysis, contrast = comparison$contrast,
                         reference = comparison$reference, test = comparison$test,
                         reference_genes = symbol_at(comparison$reference, locus),
                         test_genes = symbol_at(comparison$test, locus),
                         change = fifelse(delta == 1L, "gained", fifelse(delta == -1L, "lost", fifelse(ref, "both", "neither"))))]
          changes[[length(changes) + 1L]] <- reported
        }
      }
    }
  }
  controls <- rbindlist(lapply(methods, function(id) {
    copy(control)[, .(shortlist = id, locus, control, lead_key, pheweb_minimum_p, finngen_minimum_p,
                     covered = locus %in% symbols[shortlist == id, locus], genes = symbol_at(id, locus))]
  }))
  results <- rbindlist(pairs)
  save_table(rbindlist(totals), file.path(out, "coverage_by_shortlist.tsv"))
  save_table(results, file.path(out, "paired_coverage.tsv"))
  save_table(rbindlist(changes), file.path(out, "coronary_locus_changes.tsv"))
  save_table(controls, file.path(out, "control_loci.tsv"))
  print(results[scope == "shared_assessable", .(analysis, cohort, test, reference, test_covered,
        reference_covered, difference_pp, ci_low_pp, ci_high_pp)])
  cat("PASS: recovered the accepted assessability, original degree counts and original-to-expanded hub intervals.\n")
}

if (mode == "rank") rank_shortlists() else score_shortlists()
