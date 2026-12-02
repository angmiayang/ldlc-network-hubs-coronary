#!/usr/bin/env Rscript
# Fit the re-centred locus windows.

library(data.table)
setDTthreads(1L)
stopifnot(as.character(packageVersion("coloc")) == "5.2.3")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, dir.exists(args[1L]))
out <- args[1L]
cohorts <- c("PheWeb 411.4", "FinnGen R13")

# Load the unchanged A5 model settings and single-window fitter without its full-run entry point.
definitions <- c("case_fraction", "priors", "fit_window")
for (expr in parse("02_Methods/04_Coronary_evidence/fit_single_variant_coloc.R")) {
  if (is.call(expr) && identical(expr[[1L]], quote(`<-`)) && is.symbol(expr[[2L]]) &&
      as.character(expr[[2L]]) %in% definitions) eval(expr)
}
stopifnot(all(vapply(definitions, exists, logical(1L), envir = .GlobalEnv, inherits = FALSE)))
qc <- fread(file.path(out, "variant_matching_qc.tsv"))[lead_version == "corrected"]
variants <- fread(args[2L])
keys <- c("half_window_bp", "cohort", "locus")
stopifnot(nrow(qc) == 20L, uniqueN(qc, by = keys) == 20L, nrow(variants) == sum(qc$matched_variants))
setkeyv(variants, keys)
post <- rbindlist(lapply(seq_len(nrow(qc)), function(i) {
  w <- qc[i]
  v <- variants[w, on = keys, nomatch = 0L]
  stopifnot(nrow(v) == w$matched_variants)
  rbindlist(lapply(names(priors), function(prior) {
    fit_window(v, w, prior)[, half_window_bp := w$half_window_bp]
  }))
}))
setorder(post, half_window_bp, cohort, locus, prior)
stopifnot(nrow(post) == 40L, uniqueN(post, by = c(keys, "prior")) == 40L)
fwrite(post, file.path(out, "corrected_coloc_posteriors.tsv"), sep = "\t", na = "NA")
cat("Corrected coloc fits\n")
print(post[, .N, by = fit_status])
