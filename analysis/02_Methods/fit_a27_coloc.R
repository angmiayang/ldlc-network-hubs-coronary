# Apply the accepted coloc 5.2.3 fitter independently to both window widths.
library(data.table)
setDTthreads(1L)
stopifnot(as.character(packageVersion("coloc")) == "5.2.3")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, all(dir.exists(args)))
out <- args[1L]
matched <- args[2L]
cohorts <- c("PheWeb 411.4", "FinnGen R13")
definitions <- c("case_fraction", "priors", "fit_window")
for (expr in parse("02_Methods/fit_single_variant_coloc.R")) {
  if (is.call(expr) && identical(expr[[1L]], quote(`<-`)) && is.symbol(expr[[2L]]) &&
      as.character(expr[[2L]]) %in% definitions) eval(expr)
}
stopifnot(all(vapply(definitions, exists, logical(1L))))
qc <- fread(file.path(out, "variant_matching_qc.tsv"))
stopifnot(nrow(qc) == 1092L, uniqueN(qc, by = c("half_window_bp", "cohort", "locus")) == 1092L)
fitted <- list()
for (width in sort(unique(qc$half_window_bp))) {
  for (chrom in sort(unique(qc$chrom38))) {
    data <- fread(file.path(matched, as.character(width), sprintf("chr%02d.tsv", chrom)))
    setkey(data, cohort, locus)
    windows <- qc[half_window_bp == width & chrom38 == chrom]
    stopifnot(nrow(data) == sum(windows$matched_variants))
    for (i in seq_len(nrow(windows))) {
      row <- windows[i]
      variants <- data[list(row$cohort, row$locus), nomatch = 0L]
      fitted <- c(fitted, lapply(names(priors), function(prior) {
        fit_window(variants, row, prior)[, half_window_bp := width]
      }))
    }
  }
  cat("Completed both priors at half-width", width, "bp.\n")
}
posterior <- rbindlist(fitted)
setorder(posterior, half_window_bp, cohort, locus, prior)
stopifnot(nrow(posterior) == 2184L,
          uniqueN(posterior, by = c("half_window_bp", "cohort", "locus", "prior")) == 2184L)
fwrite(posterior, file.path(out, "coloc_fits.tsv"), sep = "\t", na = "NA")
print(posterior[, .N, by = .(half_window_bp, cohort, fit_status)])
