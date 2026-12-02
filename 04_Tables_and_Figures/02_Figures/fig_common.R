# fig_common.R
# Shared helpers for Figures 1 to 6, S1 and S2 (EJMHG-LDL-01, revision v16).
# Sourced by each figure script. Read-only access to the verified exports in
# ../../03_Results/03_Result_tables. No new analysis: every plotted value is read from, or
# counted directly from, those exports.

# UTF-8 character handling (>=, Greek letters, plotmath strings). The shell
# runner also exports LC_ALL=en_US.UTF-8; this guards direct Rscript calls.
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
if (!l10n_info()[["UTF-8"]]) stop("A UTF-8 locale (en_US.UTF-8) is required.")

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
  library(gridExtra)
  library(scales)
})

# ---------------------------------------------------------------- paths
fig_dir <- normalizePath(getwd())
if (basename(fig_dir) != "02_Figures") {
  stop("Run from the 02_Figures folder (bash run_all_figures.sh).")
}
src_dir  <- normalizePath(file.path(fig_dir, "..", "..", "03_Results", "03_Result_tables"))
log_file <- file.path(fig_dir, "figure_data_checks.log")

# Read an export CSV: title block of key,value rows, one blank row, then a
# normal CSV header and rows. All columns are read as character; numeric
# conversion is explicit.
read_export <- function(name) {
  f <- file.path(src_dir, name)
  ln <- readLines(f, encoding = "UTF-8", warn = FALSE)
  blank <- which(trimws(gsub(",", "", ln)) == "")[1]
  if (is.na(blank)) stop("No blank separator row in ", f)
  dt <- fread(f, skip = blank, colClasses = "character", encoding = "UTF-8",
              header = TRUE, na.strings = NULL)
  attr(dt, "title_block") <- ln[seq_len(blank - 1)]
  attr(dt, "file") <- name
  # File line number of each data row (header at blank + 1). Used to match
  # numbers_for_text.tsv 'Source row' entries. Assumes no embedded newlines.
  if (length(ln) - blank - 1 == nrow(dt)) dt[, .line := as.character(blank + 1 + seq_len(.N))]
  dt
}

# Cross-check plotted values against every numbers_for_text.tsv entry that
# points to the same export row and column. `vals` has columns export, line,
# column, value (numeric), label. Adds one check per matching entry.
check_against_ntt <- function(vals, prefix) {
  n <- 0L
  for (i in seq_len(nrow(vals))) {
    r <- ntt[`Source export` == vals$export[i] & `Source row` == vals$line[i] &
               `Source column` == vals$column[i]]
    for (v in unique(r[["New value"]])) {
      n <- n + 1L
      add_check(sprintf("%s: %s '%s'", prefix, vals$label[i], vals$column[i]),
                signif(vals$value[i], 12), signif(num(v), 12),
                sprintf("%s line %s", vals$export[i], vals$line[i]),
                "numbers_for_text.tsv", tol = 1e-9)
    }
  }
  invisible(n)
}

# Title block rows as a two-column table (key, value), CSV-parsed.
title_rows <- function(dt) {
  tb <- attr(dt, "title_block")
  rows <- lapply(tb, function(x) scan(text = x, what = "", sep = ",",
                                      quote = "\"", quiet = TRUE))
  data.frame(k = vapply(rows, `[`, "", 1),
             value = vapply(rows, function(r) if (length(r) >= 2)
               paste(r[-1], collapse = ",") else "", ""),
             stringsAsFactors = FALSE)
}
# Value of the first title block row with this key.
title_value <- function(dt, key) {
  tr <- title_rows(dt)
  v <- tr$value[tr$k == key]
  if (length(v) == 0) NA_character_ else v[1]
}
# Integer that immediately precedes a phrase in a title block value,
# for example title_int(edges, "Positional candidate network", "connected genes").
title_int <- function(dt, key, phrase) {
  v <- title_value(dt, key)
  m <- regmatches(v, regexpr(paste0("[0-9][0-9,]* ", phrase), v))
  if (length(m) == 0) return(NA_integer_)
  as.integer(gsub(",", "", sub(paste0(" ", phrase), "", m)))
}

num <- function(x) suppressWarnings(as.numeric(x))
yes <- function(x) x == "Yes"

# numbers_for_text.tsv: verified mapping of manuscript numbers to export
# cells, used only as an independent expected value in the checks.
ntt <- fread(file.path(src_dir, "numbers_for_text.tsv"), sep = "\t",
             colClasses = "character", encoding = "UTF-8", na.strings = NULL)
ntt_value <- function(export, row = NULL, column = NULL, check = NULL) {
  r <- ntt[`Source export` == export]
  if (!is.null(row)) r <- r[`Source row` == row]
  if (!is.null(column)) r <- r[`Source column` == column]
  if (!is.null(check)) r <- r[`Check` == check]
  v <- unique(r[["New value"]])
  if (length(v) != 1) return(NA_character_)
  v
}

# ------------------------------------------------- fixed list colours
# Okabe-Ito colour-blind-safe palette. One fixed colour per list, used in
# every figure. Yellow (#F0E442) is kept for the "Hubs and Discovery"
# overlap category, never for a list.
list_cols <- c(
  "Hubs"          = "#D55E00",  # vermillion
  "Discovery"     = "#0072B2",  # blue
  "TOP_LOCI"      = "#009E73",  # bluish green
  "Degree-only"   = "#E69F00",  # orange
  "L2G"           = "#CC79A7",  # reddish purple
  "Expanded hubs" = "#56B4E9",  # sky blue
  "NOTEXT_HUBS"   = "#000000",  # black
  "LOCUS_HUBS"    = "#8F3A00",  # dark vermillion (hub-derived)
  "UNION"         = "#666666"   # grey (hubs plus discovery)
)
col_both    <- "#F0E442"  # Okabe-Ito yellow: in both Hubs and Discovery
col_neither <- "#BDBDBD"  # light grey: in neither list / all connected genes
col_absent  <- "#E5E5E5"  # very light grey: not assessed or no data

# Export shortlist codes to the names printed in figures.
code_to_name <- c(
  HUBS = "Hubs", DISCOVERY = "Discovery", DEGREE = "Degree-only",
  TOP_LOCI = "TOP_LOCI", L2G = "L2G", NOTEXT_HUBS = "NOTEXT_HUBS",
  EXPONLY_HUBS = "EXPONLY_HUBS", LOCUS_HUBS = "LOCUS_HUBS", UNION = "UNION",
  DISCOVERY_U = "DISCOVERY_U", HUBS_U = "HUBS_U", TOP_LOCI_U = "TOP_LOCI_U",
  EXPANDED_HUBS = "Expanded hubs")

# Coronary outcome keys used in Figure 4.
outcome_lab <- c(regional = "Regional\nevidence",
                 sign_nom = "Lead sign\nP < 0.05",
                 sign_adj = "Lead sign\nP < 0.05/266",
                 coloc = "Coloc\nPP.H4 ≥ 0.80",
                 conc_coloc = "Concordant\ncoloc")
outcome_key <- function(x) fcase(
  x == "Regional coronary evidence", "regional",
  x == "Nominal lead-sign concordance", "sign_nom",
  x == "Adjusted lead-sign concordance", "sign_adj",
  x == "Colocalisation", "coloc",
  x == "Primary colocalisation", "coloc",
  x == "Direction-concordant colocalisation", "conc_coloc",
  x == "Concordant colocalisation", "conc_coloc",
  default = NA_character_)

# ----------------------------------------------------------- theme
base_family <- "Arial"
theme_fig <- function(base_size = 7.5) {
  theme_bw(base_size = base_size, base_family = base_family) +
    theme(
      plot.background   = element_rect(fill = "white", colour = NA),
      panel.background  = element_rect(fill = "white", colour = NA),
      panel.grid        = element_line(colour = "grey92", linewidth = 0.25),
      panel.grid.minor  = element_blank(),
      panel.border      = element_rect(colour = "grey40", linewidth = 0.3),
      strip.background  = element_rect(fill = "grey95", colour = "grey40",
                                       linewidth = 0.3),
      strip.text        = element_text(size = 7.5, margin = margin(2, 2, 2, 2)),
      axis.text         = element_text(size = 7, colour = "black"),
      axis.title        = element_text(size = 7.5),
      axis.ticks        = element_line(colour = "grey40", linewidth = 0.3),
      legend.text       = element_text(size = 7),
      legend.title      = element_text(size = 7.5),
      legend.key.size   = unit(3.2, "mm"),
      legend.background = element_rect(fill = "white", colour = NA),
      plot.tag          = element_text(face = "bold", size = 9),
      plot.tag.position = "topleft",
      plot.tag.location = "margin",
      plot.title        = element_text(size = 8, face = "plain"),
      plot.margin       = margin(4, 4, 4, 4)
    )
}

# ---------------------------------------------------------- output
# `build` is a function returning a grob. It is called after each Cairo device
# is opened, so text metrics (Arial via fontconfig) come from that device.
save_fig <- function(build, stem, width_mm, height_mm) {
  png_file <- file.path(fig_dir, paste0(stem, ".png"))
  pdf_file <- file.path(fig_dir, paste0(stem, ".pdf"))
  png(png_file, width = width_mm, height = height_mm, units = "mm",
      res = 300, type = "cairo", bg = "white", family = base_family)
  grid.newpage(); grid.draw(build()); invisible(dev.off())
  cairo_pdf(pdf_file, width = width_mm / 25.4, height = height_mm / 25.4,
            family = base_family, bg = "white")
  grid.newpage(); grid.draw(build()); invisible(dev.off())
  message("Wrote ", png_file, " and ", pdf_file)
}

# ----------------------------------------------------------- checks
# Each check: description, value shown in the figure (read or counted from an
# export), expected value and its source (manuscript text, title block, a second export,
# or numbers_for_text.tsv), and the CSV trace.
.checks <- new.env()
.checks$rows <- list()
add_check <- function(desc, computed, expected, trace, expected_src,
                      tol = 0, note = "") {
  comp_n <- suppressWarnings(as.numeric(computed))
  exp_n  <- suppressWarnings(as.numeric(expected))
  ok <- if (length(computed) == 1 && length(expected) == 1 &&
            !is.na(comp_n) && !is.na(exp_n)) {
    abs(comp_n - exp_n) <= tol + 1e-9
  } else {
    identical(as.character(computed), as.character(expected))
  }
  .checks$rows[[length(.checks$rows) + 1]] <- data.frame(
    status = if (isTRUE(ok)) "PASS" else "FAIL", desc = desc,
    computed = paste(as.character(computed), collapse = ";"),
    expected = paste(as.character(expected), collapse = ";"),
    expected_src = expected_src, trace = trace, note = note,
    stringsAsFactors = FALSE)
  invisible(ok)
}

fig_order <- c("Figure 1", "Figure 2", "Figure 3", "Figure 4", "Figure 5",
               "Figure 6", "Figure S1", "Figure S2")

# Write (or replace) this figure's section in figure_data_checks.log,
# keeping the sections of other figures. Sections are ordered by figure.
write_checks <- function(fig_label, extra_lines = character()) {
  ck <- do.call(rbind, .checks$rows)
  stamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
  body <- c(
    sprintf("==== %s ====", fig_label),
    sprintf("Run: %s. Script: %s.", stamp, current_script),
    sprintf("Checks: %d, PASS: %d, FAIL: %d.", nrow(ck),
            sum(ck$status == "PASS"), sum(ck$status == "FAIL")),
    extra_lines,
    sprintf("%s | %s | figure value = %s | expected = %s (%s) | trace: %s%s",
            ck$status, ck$desc, ck$computed, ck$expected, ck$expected_src,
            ck$trace, ifelse(nzchar(ck$note), paste0(" | note: ", ck$note), "")),
    "")
  header <- c(
    "Figure data checks for EJMHG-LDL-01 revision v16, Figures 1 to 6.",
    "Each line: status | check | value plotted (read or counted from the export) | expected value (source) | export trace.",
    "Source exports: 03_Results/03_Result_tables/*.csv (read-only). numbers_for_text.tsv in the same folder supplies independent expected values.",
    "No value was adjusted to match an expected value.",
    "")
  sections <- list()
  if (file.exists(log_file)) {
    old <- readLines(log_file, encoding = "UTF-8", warn = FALSE)
    starts <- grep("^==== Figure S?[0-9]+ ====$", old)
    if (length(starts)) {
      ends <- c(starts[-1] - 1, length(old))
      for (i in seq_along(starts)) {
        lab <- sub("^==== (Figure S?[0-9]+) ====$", "\\1", old[starts[i]])
        sections[[lab]] <- old[starts[i]:ends[i]]
      }
    }
  }
  sections[[fig_label]] <- body
  ord <- order(match(names(sections), fig_order))
  out <- c(header, unlist(sections[ord], use.names = FALSE))
  writeLines(out, log_file, useBytes = TRUE)
  message(sprintf("%s checks: %d PASS, %d FAIL", fig_label,
                  sum(ck$status == "PASS"), sum(ck$status == "FAIL")))
  invisible(ck)
}

# ------------------------------------------------- locus representation
# Gene to locus links: list_membership.csv 'Linked LDL-C loci' (one locus per
# gene in every list). A list represents a locus when it contains at least
# one gene linked to that locus.
load_membership <- function() {
  lm <- read_export("list_membership.csv")
  m <- lm[, .(code = `Shortlist code`, gene_id = `Stable Ensembl gene ID`,
              symbol = `Gene symbol`, locus = `Linked LDL-C loci`)]
  if (any(grepl("[^A-Z0-9]", m$locus)) || any(!nzchar(m$locus)))
    stop("Unexpected 'Linked LDL-C loci' format (expected one locus ID per gene).")
  m[, list_name := unname(code_to_name[code])]
  m[]
}

# Row label gene for a locus (orientation only, not a causal-gene claim):
# (1) the gene selected at that locus by the most of the five lists
#     Hubs, Discovery, TOP_LOCI, Degree-only and L2G;
# (2) ties, and loci represented by none of the five lists, resolved by the
#     positional nominee (integrated_candidates_network_ranks.csv
#     'Positional nominee' = Yes) whose GRCh38 gene start is nearest the
#     LDL-C lead position (leads_and_windows.csv); then alphabetical.
five_lists <- c("Hubs", "Discovery", "TOP_LOCI", "Degree-only", "L2G")
locus_label_genes <- function(loci, mem = load_membership()) {
  ic <- read_export("integrated_candidates_network_ranks.csv")
  lw <- read_export("leads_and_windows.csv")
  lead <- setNames(num(lw[["Lead GRCh38 position"]]), lw[["Locus ID"]])
  start <- setNames(num(ic[["GRCh38 gene start"]]), ic[["Gene symbol"]])
  out <- character(length(loci)); names(out) <- loci
  for (L in loci) {
    sel <- mem[locus == L & list_name %in% five_lists]
    if (nrow(sel)) {
      cnt <- sel[, .(n = uniqueN(list_name)), by = symbol]
      cand <- cnt[n == max(n)]$symbol
    } else {
      cand <- ic[`Assigned locus IDs` == L & `Positional nominee` == "Yes",
                 `Gene symbol`]
    }
    d <- abs(start[cand] - lead[L]); d[is.na(d)] <- Inf
    out[L] <- cand[order(d, cand)][1]
  }
  out
}

# plotmath label "L011 PSRC1" with the gene symbol in italics.
locus_expr <- function(locus, gene, suffix = "") {
  sfx <- ifelse(nzchar(suffix), sprintf('*"%s"', suffix), "")
  sprintf('"%s"~italic("%s")%s', locus, gene, sfx)
}

# Every text label drawn in a grob tree (ggplot gtables, grid gTrees, text
# grobs; plotmath expressions are deparsed).
collect_labels <- function(g) {
  out <- character()
  walk <- function(x) {
    if (is.null(x)) return()
    if (inherits(x, "text") || inherits(x, "titleGrob") && !is.null(x$label)) {
      lab <- x$label
      out <<- c(out, if (is.expression(lab) || is.language(lab))
        vapply(as.list(lab), function(e) paste(deparse(e), collapse = ""), "")
        else as.character(lab))
    }
    if (!is.null(x$children)) for (ch in x$children) walk(ch)
    if (!is.null(x$grobs)) for (ch in x$grobs) walk(ch)
  }
  walk(g)
  unique(out[!is.na(out) & nzchar(out)])
}

# Words and marks that must not appear in figure text (house style rules).
# The dagger is banned as a post hoc mark; Figure 6 keeps its v15 dagger,
# which marks loci failing the lead-sign criterion in both cohorts, through
# the `allow` argument.
banned_words <- c("52", "96", "original", "frozen", "corrected", "archived",
                  "post hoc", "audit", "saved", "†", "‡", "—")
check_text <- function(fig_label, build, allow = character()) {
  # Build inside a Cairo device so text metrics use Arial via fontconfig.
  tmp <- tempfile(fileext = ".pdf")
  cairo_pdf(tmp, width = 7, height = 7, family = base_family)
  s <- tryCatch(collect_labels(if (is.function(build)) build() else build),
                finally = { invisible(dev.off()); unlink(tmp) })
  bw <- setdiff(banned_words, allow)
  hits <- unlist(lapply(bw, function(w)
    if (w %in% c("52", "96")) s[grepl(paste0("(^|[^0-9.,])", w, "($|[^0-9])"), s)]
    else s[grepl(tolower(w), tolower(s), fixed = TRUE)]))
  add_check(sprintf("%s: figure text free of banned words and marks", fig_label),
            if (length(hits)) paste(unique(hits), collapse = " / ") else "none",
            "none", sprintf("all %d text labels drawn in the figure", length(s)),
            "house style rules",
            note = if (length(allow)) sprintf("allowed: %s", paste(allow, collapse = " "))
                   else "")
  invisible(s)
}
