# Use saved Analysis 09 draws and size-matched draws on the re-nominated graph.

random_pools <- function(candidates, links, all_loci) {
  setorder(candidates, gene)
  available <- which(is.finite(candidates$degree) & candidates$degree > 0)
  counts <- links[locus %in% all_loci, .(noncontrol_loci = uniqueN(locus)), by = gene]
  candidates[, noncontrol_loci := 0L]
  candidates[counts, noncontrol_loci := i.noncontrol_loci, on = "gene"]
  strata <- paste(candidates$degree, candidates$noncontrol_loci, sep = ":")
  list(genes = candidates$gene, available = available, strata = strata)
}

random_draw_indices <- function(pool, anchor, reference) {
  indices <- match(anchor, pool$genes)
  stopifnot(!anyNA(indices), all(indices %in% pool$available), !anyDuplicated(indices))
  seed <- if (reference == "uniform") 43042L else 43043L
  if (reference == "uniform") {
    strata <- list(pool$available)
    sizes <- length(anchor)
  } else {
    requirements <- table(pool$strata[indices])
    strata <- split(pool$available, pool$strata[pool$available])[names(requirements)]
    sizes <- as.integer(requirements)
  }
  stopifnot(all(lengths(strata) >= sizes))
  set.seed(seed)
  replicate(10000L, as.integer(unlist(Map(function(group, size) {
    group[sample.int(length(group), size)]
  }, strata, sizes), use.names = FALSE)))
}

random_reference <- function(draws, pool, anchor, links, universe, reference, version, archived_counts = NULL) {
  anchor_index <- match(anchor, pool$genes)
  stopifnot(ncol(draws) == 10000L, nrow(draws) == length(anchor), all(draws %in% pool$available),
            all(apply(draws, 2L, anyDuplicated) == 0L))
  overlap <- colSums(matrix(draws %in% anchor_index, nrow(draws)))
  forced <- lower_overlap <- NA_integer_
  if (reference == "exact_matched") {
    required <- table(pool$strata[anchor_index])
    availability <- table(pool$strata[pool$available])[names(required)]
    counts <- vapply(seq_len(ncol(draws)), function(i) {
      tabulate(match(pool$strata[draws[, i]], names(required)), nbins = length(required))
    }, integer(length(required)))
    stopifnot(all(counts == as.integer(required)))
    forced <- sum(required[availability == required])
    lower_overlap <- sum(pmax(0L, as.integer(required) * 2L - as.integer(availability)))
    stopifnot(all(overlap >= lower_overlap))
  }
  selected <- matrix(FALSE, nrow = length(pool$genes), ncol = ncol(draws))
  selected[cbind(c(draws), rep(seq_len(ncol(draws)), each = nrow(draws)))] <- TRUE
  linked <- links[locus %in% universe]
  loci_by_gene <- split(linked$gene, linked$locus)
  represented <- matrix(FALSE, nrow = length(universe), ncol = ncol(draws), dimnames = list(universe, NULL))
  for (id in names(loci_by_gene)) {
    indices <- match(loci_by_gene[[id]], pool$genes)
    stopifnot(!anyNA(indices))
    represented[id, ] <- colSums(selected[indices, , drop = FALSE]) > 0L
  }
  meta <- data.table(reference_version = version, reference = reference, genes_per_draw = nrow(draws),
                     seed = if (reference == "uniform") 43042L else 43043L, draws = ncol(draws),
                     connected_pool = length(pool$available), forced_anchor_genes = forced,
                     minimum_possible_anchor_overlap = lower_overlap,
                     observed_min_overlap = min(overlap), median_overlap = median(overlap), max_overlap = max(overlap))
  list(represented = represented, metadata = meta, archived_counts = archived_counts)
}

prepare_random_references <- function(out, universe, frozen_genes, original_links, revised_degrees, revised_links,
                                      frozen_hubs, revised_hubs, archived_path) {
  frozen_pool <- random_pools(frozen_genes, original_links, universe)
  revised_candidates <- merge(unique(revised_links[, .(gene)]), revised_degrees, by = "gene", all.x = TRUE)
  revised_pool <- random_pools(revised_candidates, revised_links, universe)
  stopifnot(length(frozen_pool$available) == 468L)
  with_gzip <- gzfile(archived_path, "rt")
  archived <- as.data.table(read.delim(with_gzip, stringsAsFactors = FALSE))
  close(with_gzip)
  stopifnot(nrow(archived) == 20000L, setequal(archived$reference, c("uniform", "exact_matched")))
  contexts <- list()
  new_draws <- list()
  for (ref in c("uniform", "exact_matched")) {
    saved <- archived[reference == ref][order(draw)]
    stopifnot(identical(saved$draw, seq_len(10000L)))
    draw_ids <- strsplit(saved$gene_ids, ",", fixed = TRUE)
    stopifnot(all(lengths(draw_ids) == 52L))
    ids <- matrix(match(unlist(draw_ids, use.names = FALSE), frozen_pool$genes), nrow = 52L)
    contexts[[paste("frozen", 52L, ref)]] <- random_reference(
      ids, frozen_pool, frozen_hubs, original_links, universe, ref, "frozen",
      list("PheWeb 411.4" = saved$pheweb_covered, "FinnGen R13" = saved$finngen_covered))
    for (anchor in list(frozen_hubs, revised_hubs)) {
      ids <- random_draw_indices(revised_pool, anchor, ref)
      size <- length(anchor)
      contexts[[paste("renominated", size, ref)]] <- random_reference(
        ids, revised_pool, anchor, revised_links, universe, ref, "renominated")
      new_draws[[length(new_draws) + 1L]] <- data.table(
        genes_per_draw = size, reference = ref, draw = seq_len(ncol(ids)),
        gene_ids = apply(ids, 2L, function(indices) paste(revised_pool$genes[sort(indices)], collapse = ",")))
    }
  }
  manifest <- rbindlist(lapply(contexts, "[[", "metadata"))
  stopifnot(manifest[reference_version == "frozen" & reference == "exact_matched",
                     forced_anchor_genes == 20L & minimum_possible_anchor_overlap == 27L & median_overlap == 36])
  fwrite(manifest, file.path(out, "random_reference_manifest.tsv"), sep = "\t", na = "NA")
  fwrite(rbindlist(new_draws), file.path(out, "revised_random_draws.tsv.gz"), sep = "\t", compress = "gzip")
  contexts
}

bootstrap_percentile <- function(random_locus, observed_locus, chromosome, weights) {
  n_selected <- ncol(observed_locus)
  if (!length(chromosome)) return(matrix(numeric(), nrow = n_selected, ncol = 0L))
  random_blocks <- rowsum(random_locus * 1L, chromosome, reorder = FALSE)
  observed_blocks <- rowsum(observed_locus * 1L, chromosome, reorder = FALSE)
  observed <- crossprod(observed_blocks, weights)
  values <- matrix(NA_real_, nrow = n_selected, ncol = ncol(weights))
  for (i in seq.int(1L, ncol(weights), by = 64L)) {
    j <- i:min(i + 63L, ncol(weights))
    reference <- crossprod(random_blocks, weights[, j, drop = FALSE])
    for (column in seq_along(j)) {
      ref <- reference[, column]
      obs <- observed[, j[column]]
      frequency <- tabulate(ref + 1L, nbins = max(ref, obs) + 1L)
      percentile <- 100 * (cumsum(frequency) - frequency / 2) / length(ref)
      values[, j[column]] <- percentile[obs + 1L]
    }
  }
  values
}

score_random_references <- function(x, positive, observed, info, meta, contexts, contrasts) {
  ids <- x$locus[positive]
  chr <- x$chrom38[positive]
  weights <- draw_blocks(chr)
  represented <- observed[positive, , drop = FALSE]
  observed_counts <- colSums(represented)
  n_chr <- uniqueN(chr)
  rows <- pairs <- list()
  for (reference in c("uniform", "exact_matched")) {
    draws <- matrix(NA_real_, nrow = nrow(info), ncol = ncol(weights),
                    dimnames = list(info$list_id, NULL))
    point <- setNames(numeric(nrow(info)), info$list_id)
    grouping <- split(seq_len(nrow(info)), paste(info$membership_version, info$list_size, reference))
    for (key in names(grouping)) {
      selected <- grouping[[key]]
      context <- contexts[[key]]
      random <- context$represented[ids, , drop = FALSE]
      counts <- colSums(random)
      if (meta$lead_version == "frozen" && meta$scope == "all_assessable" && meta$half_window_bp == 500000L) {
        stopifnot(identical(as.integer(counts), context$archived_counts[[meta$cohort]]))
      }
      range <- as.numeric(quantile(counts, c(.025, .5, .975), type = 1L))
      group_draws <- bootstrap_percentile(random, represented[, selected, drop = FALSE], chr, weights)
      draws[selected, ] <- group_draws
      for (i in selected) {
        id <- info$list_id[i]
        obs <- observed_counts[[id]]
        point[[id]] <- 100 * (mean(counts < obs) + 0.5 * mean(counts == obs))
        bounds <- interval(draws[id, ], n_chr)
        rows[[length(rows) + 1L]] <- cbind(copy(meta)[, reference_distribution := reference], info[i],
          data.table(assessable_loci = nrow(x), positive_loci = length(ids), observed_covered = obs,
                     reference_p025 = range[1L], reference_median = range[2L], reference_p975 = range[3L],
                     midrank_percentile = point[[id]], ci_low_percentile = bounds[1L], ci_high_percentile = bounds[2L],
                     contributing_chromosomes = n_chr, valid_bootstrap_draws = sum(is.finite(draws[id, ]))))
      }
    }
    pairs[[length(pairs) + 1L]] <- paired_estimates(copy(meta)[, reference_distribution := reference], "random_percentile",
                                                   point, draws, contrasts, n_chr)
  }
  list(scores = rbindlist(rows), paired = rbindlist(pairs))
}
