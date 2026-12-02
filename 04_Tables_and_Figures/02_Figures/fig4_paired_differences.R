# fig4_paired_differences.R
# Figure 4. Paired coverage differences against Discovery (panel A) and
# coverage against positive yield for regional coronary evidence (panel B).
# Inputs: coverage_yield_contrasts_main.csv (HUBS, DEGREE, TOP_LOCI,
#         EXPANDED_HUBS and DISCOVERY: coverage, yield and list minus
#         DISCOVERY contrasts),
#         comparator_coverage_contrasts.csv (L2G and NOTEXT_HUBS against
#         DISCOVERY), locus_aware_coverage_contrasts.csv (LOCUS_HUBS against
#         DISCOVERY; UNION against DISCOVERY_U).
# Scope: full assessable non-control sets (PheWeb 266, FinnGen 263 loci),
#        ±500 kb windows, primary colocalisation prior (PP.H4 >= 0.80).
#        Intervals: unadjusted 95% percentile paired chromosome-block
#        bootstrap, 2,000 resamples, seed 43042 (export title blocks).
# Filled point: the interval excludes zero (lower limit > 0 or upper limit
# < 0); an interval ending exactly at zero includes zero.

current_script <- "fig4_paired_differences.R"
source("fig_common.R")

cy <- read_export("coverage_yield_contrasts_main.csv")
cc <- read_export("comparator_coverage_contrasts.csv")
lc <- read_export("locus_aware_coverage_contrasts.csv")

cy[, outcome := outcome_key(`Coronary evidence rule`)]
cc[, outcome := outcome_key(`Coronary outcome`)]
lc[, outcome := outcome_key(`Coronary outcome`)]
stopifnot(!anyNA(cc$outcome), !anyNA(lc$outcome), !anyNA(cy$outcome))
cohort_levels <- c("PheWeb 411.4", "FinnGen R13")

# ------------------------------------------------------ panel A data
a_main <- cy[`Assessable set` == "Full assessable set" &
               `Window half-width in kilobases` == "500" &
               `Shortlist code` %in% c("HUBS", "DEGREE", "TOP_LOCI", "EXPANDED_HUBS"),
             .(cohort = `Coronary cohort`, outcome,
               list_name = unname(code_to_name[`Shortlist code`]),
               ref = "DISCOVERY",
               diff = num(`Coverage minus discovery in percentage points`),
               lo = num(`Paired coverage bootstrap 95% lower limit`),
               hi = num(`Paired coverage bootstrap 95% upper limit`),
               flag = `Paired coverage interval excludes zero`,
               flag_excl = `Paired coverage interval excludes zero` == "Yes",
               export = "coverage_yield_contrasts_main.csv", line = .line,
               c_diff = "Coverage minus discovery in percentage points",
               c_lo = "Paired coverage bootstrap 95% lower limit",
               c_hi = "Paired coverage bootstrap 95% upper limit")]
a_comp <- cc[`Assessable set` == "Full assessable set" & Metric == "Coverage" &
               `Reference list` == "DISCOVERY" & `Test list` %in% c("L2G", "NOTEXT_HUBS"),
             .(cohort = `Coronary cohort`, outcome,
               list_name = unname(code_to_name[`Test list`]), ref = `Reference list`,
               diff = num(`Difference, percentage points`),
               lo = num(`95% lower limit`), hi = num(`95% upper limit`),
               flag = `Interval relation to zero`,
               flag_excl = `Interval relation to zero` != "contains zero",
               export = "comparator_coverage_contrasts.csv", line = .line,
               c_diff = "Difference, percentage points",
               c_lo = "95% lower limit", c_hi = "95% upper limit")]
a_loc <- lc[`Row type` == "Paired contrast" & Metric == "Coverage" &
              ((Shortlist == "LOCUS_HUBS" & `Reference shortlist` == "DISCOVERY") |
               (Shortlist == "UNION" & `Reference shortlist` == "DISCOVERY_U")),
            .(cohort = Cohort, outcome,
              list_name = unname(code_to_name[Shortlist]), ref = `Reference shortlist`,
              diff = num(`Difference (percentage points)`),
              lo = num(`95% interval lower bound`), hi = num(`95% interval upper bound`),
              flag = `Interval relative to zero`,
              flag_excl = `Interval relative to zero` != "contains zero",
              export = "locus_aware_coverage_contrasts.csv", line = .line,
              c_diff = "Difference (percentage points)",
              c_lo = "95% interval lower bound", c_hi = "95% interval upper bound")]
A <- rbind(a_main, a_comp, a_loc)
A[, excl := lo > 0 | hi < 0]

listA <- c("Hubs", "Degree-only", "TOP_LOCI", "Expanded hubs", "L2G", "NOTEXT_HUBS",
           "LOCUS_HUBS", "UNION")   # v15 Figure 4 row order
A[, list_name := factor(list_name, levels = rev(listA))]
A[, outcome := factor(outcome, levels = names(outcome_lab))]
A[, cohort := factor(cohort, levels = cohort_levels)]
A[, fillc := ifelse(excl, unname(list_cols[as.character(list_name)]), "white")]

# ------------------------------------------------------ checks (A)
add_check("A: plotted intervals", nrow(A), length(listA) * 5 * 2,
          "coverage_yield_contrasts_main.csv, comparator_coverage_contrasts.csv, locus_aware_coverage_contrasts.csv",
          "design: 8 lists x 5 outcomes x 2 cohorts (v15 rows)")
add_check("A: Expanded hubs intervals (5 outcomes x 2 cohorts, minus DISCOVERY)",
          A[list_name == "Expanded hubs" & ref == "DISCOVERY", .N], 10,
          "coverage_yield_contrasts_main.csv 'Shortlist code' = EXPANDED_HUBS", "v15 Figure 4 rows (layout kept)")
add_check("A: one interval per list, outcome and cohort",
          nrow(unique(A[, .(list_name, outcome, cohort)])), nrow(A), "panel A data", "design")
add_check("A: no missing estimates or limits", sum(is.na(A[, .(diff, lo, hi)])), 0,
          "panel A data", "design")
add_check("A: estimate lies within its interval", all(A$lo <= A$diff & A$diff <= A$hi), TRUE,
          "panel A data", "internal consistency")
add_check("A: filled points (lower > 0 or upper < 0) agree with the export interval flag",
          all(A$excl == A$flag_excl), TRUE,
          "export columns 'Paired coverage interval excludes zero', 'Interval relation to zero', 'Interval relative to zero'",
          "export interval flags")
add_check("A: intervals with a limit exactly at zero are shown as including zero",
          A[lo == 0 | hi == 0, sum(excl)], 0, "panel A data", "definition (an interval ending at 0 includes zero)",
          note = sprintf("%d intervals end exactly at 0", A[lo == 0 | hi == 0, .N]))
add_check("A: reference for UNION is DISCOVERY_U; all others DISCOVERY",
          paste(sort(unique(A[list_name == "UNION", ref])), paste(sort(unique(A[list_name != "UNION", ref])), collapse = ","), sep = "; "),
          "DISCOVERY_U; DISCOVERY", "panel A data", "manuscript")
# Coloc rows: primary prior only, 500 kb window.
add_check("A: colocalisation rows use the primary prior",
          all(grepl("^Primary", cy[`Assessable set` == "Full assessable set" & `Window half-width in kilobases` == "500" &
                                     outcome %in% c("coloc", "conc_coloc"), `Threshold or prior`])),
          TRUE, "coverage_yield_contrasts_main.csv 'Threshold or prior'", "Methods (primary prior)")
# Cross-check every plotted estimate and limit against numbers_for_text.tsv
# entries that point to the same export cell.
vals <- rbind(
  A[, .(export, line, column = c_diff, value = diff, label = sprintf("%s %s %s", list_name, cohort, outcome))],
  A[, .(export, line, column = c_lo, value = lo, label = sprintf("%s %s %s", list_name, cohort, outcome))],
  A[, .(export, line, column = c_hi, value = hi, label = sprintf("%s %s %s", list_name, cohort, outcome))])
n_ntt_A <- check_against_ntt(vals, "A: numbers_for_text")
# PheWeb regional HUBS minus DISCOVERY equals the exact paired comparison export.
mc <- read_export("primary_mcnemar.csv")
r <- A[list_name == "Hubs" & cohort == "PheWeb 411.4" & outcome == "regional"]
add_check("A: Hubs minus Discovery, PheWeb regional, equals primary_mcnemar.csv bootstrap columns",
          sprintf("%.6f; %.6f; %.6f", r$diff, r$lo, r$hi),
          mc[`Test shortlist` == "HUBS" & `Reference shortlist` == "DISCOVERY",
             sprintf("%.6f; %.6f; %.6f", num(`Coverage difference in percentage points`),
                     num(`Paired bootstrap lower 95% limit`), num(`Paired bootstrap upper 95% limit`))],
          "coverage_yield_contrasts_main.csv", "primary_mcnemar.csv")
excl_tab <- A[excl == TRUE][order(list_name, cohort, outcome)]

# ------------------------------------------------------ panel B data
# Regional outcome, full assessable sets. Coverage = covered positives /
# all positives; yield = covered positives / represented assessable loci.
b_main <- cy[`Assessable set` == "Full assessable set" & outcome == "regional" &
               `Window half-width in kilobases` == "500" &
               `Shortlist code` %in% c("HUBS", "DISCOVERY", "DEGREE", "TOP_LOCI", "EXPANDED_HUBS"),
             .(cohort = `Coronary cohort`, list_name = unname(code_to_name[`Shortlist code`]),
               covered = num(`Represented positive loci`), pos = num(`Positive loci`),
               rep = num(`Represented assessable loci`),
               coverage = num(`Coverage percent`), yield = num(`Positive yield percent`))]
cov_c <- cc[`Assessable set` == "Full assessable set" & outcome == "regional" &
              `Reference list` == "DISCOVERY" & `Test list` %in% c("L2G", "NOTEXT_HUBS")]
b_comp <- merge(
  cov_c[Metric == "Coverage", .(cohort = `Coronary cohort`, list_name = unname(code_to_name[`Test list`]),
        covered = num(`Test list covered positives`), pos = num(`Positive loci`),
        rep = num(`Test list represented assessable loci`),
        coverage = num(`Test list estimate, percent`))],
  cov_c[Metric == "Positive yield", .(cohort = `Coronary cohort`, list_name = unname(code_to_name[`Test list`]),
        yield = num(`Test list estimate, percent`))], by = c("cohort", "list_name"))
lr <- lc[`Row type` == "List estimate" & outcome == "regional" & Shortlist == "LOCUS_HUBS"]
b_loc <- merge(
  lr[Metric == "Coverage", .(cohort = Cohort, list_name = unname(code_to_name[Shortlist]),
     covered = num(`Shortlist covered positives`), pos = num(`Positive loci`),
     rep = num(`Shortlist represented loci`), coverage = num(`Shortlist estimate (%)`))],
  lr[Metric == "Positive yield", .(cohort = Cohort, list_name = unname(code_to_name[Shortlist]),
     yield = num(`Shortlist estimate (%)`))], by = c("cohort", "list_name"))
B <- rbind(b_main, b_comp, b_loc)
listB <- c("Hubs", "Discovery", "Degree-only", "TOP_LOCI", "Expanded hubs", "L2G",
           "NOTEXT_HUBS", "LOCUS_HUBS")   # v15 Figure 4 panel B lists

# ------------------------------------------------------ checks (B)
add_check("B: plotted points", nrow(B), length(listB) * 2, "panel B data", "design: 8 lists x 2 cohorts (v15 points)")
add_check("B: coverage equals covered positives / positives",
          all(abs(B$coverage - 100 * B$covered / B$pos) < 1e-9), TRUE,
          "export coverage and count columns", "definition (title blocks)")
add_check("B: yield equals covered positives / represented assessable loci",
          all(abs(B$yield - 100 * B$covered / B$rep) < 1e-9), TRUE,
          "export yield and count columns", "definition (title blocks)")
add_check("B: positives per cohort (PheWeb; FinnGen)",
          paste(B[cohort == "PheWeb 411.4", unique(pos)], B[cohort == "FinnGen R13", unique(pos)], sep = "; "),
          "14; 36", "export 'Positive loci' columns", "manuscript")
for (co in cohort_levels) for (ln in c("Hubs", "Discovery", "TOP_LOCI")) {
  code <- setNames(names(code_to_name), code_to_name)[[ln]]
  l2 <- lc[`Row type` == "List estimate" & outcome == "regional" & Cohort == co & Shortlist == code]
  add_check(sprintf("B: %s %s coverage and yield equal locus_aware_coverage_contrasts.csv list estimates", co, ln),
            B[cohort == co & list_name == ln, sprintf("%.6f; %.6f", coverage, yield)],
            sprintf("%.6f; %.6f", num(l2[Metric == "Coverage", `Shortlist estimate (%)`]),
                    num(l2[Metric == "Positive yield", `Shortlist estimate (%)`])),
            "coverage_yield_contrasts_main.csv", "locus_aware_coverage_contrasts.csv")
}
# Covered positives agree with the per-locus counts drawn in Figure 3.
re  <- read_export("regional_evidence_hub_lists.csv")
mem <- load_membership()
assess_col <- c("PheWeb 411.4" = "PheWeb regional assessment", "FinnGen R13" = "FinnGen regional assessment")
ctrl <- re[nzchar(`Reserved control gene`), `Locus ID`]
for (co in cohort_levels) {
  posl <- re[get(assess_col[co]) == "Regional positive" & !`Locus ID` %in% ctrl, `Locus ID`]
  cnt <- sapply(listB, function(ln) length(intersect(posl, mem[list_name == ln, locus])))
  add_check(sprintf("B: %s covered positives equal list_membership.csv x regional_evidence_hub_lists.csv counts", co),
            paste(B[cohort == co][match(listB, list_name), covered], collapse = ","),
            paste(cnt, collapse = ","), "panel B data", "Figure 3 rule")
}

# ------------------------------------------------------ panel A plot
# Left limit on a multiple of 20 (labelled); right limit a few points past the
# largest upper limit and left unlabelled, so tick labels of adjacent facets
# do not collide.
xlim_a <- c(floor(min(A$lo) / 20) * 20, max(A$hi) + 6)
brk_a <- seq(xlim_a[1], floor(max(A$hi) / 20) * 20, 20)
pA <- ggplot(A, aes(y = list_name)) +
  geom_vline(xintercept = 0, colour = "grey35", linewidth = 0.35,
             linetype = "dashed") +
  geom_linerange(aes(xmin = lo, xmax = hi, colour = list_name),
                 linewidth = 0.55) +
  geom_point(aes(x = diff, colour = list_name, fill = fillc), shape = 21,
             size = 1.7, stroke = 0.55) +
  facet_grid(outcome ~ cohort, labeller = labeller(outcome = outcome_lab)) +
  scale_colour_manual(values = list_cols, guide = "none") +
  scale_fill_identity() +
  scale_x_continuous(breaks = brk_a, limits = xlim_a) +
  labs(x = "Coverage minus Discovery, or UNION minus DISCOVERY_U (percentage points)",
       y = NULL, tag = "A") +
  theme_fig() +
  theme(strip.text.y = element_text(angle = 0, hjust = 0, size = 7),
        panel.grid.major.y = element_blank(),
        panel.spacing.y = unit(1.2, "mm"),
        panel.spacing.x = unit(4, "mm"))
add_check("A: no interval clipped by the axis limits",
          all(A$lo >= xlim_a[1] & A$hi <= xlim_a[2]), TRUE, "panel A axis", "design")

# ------------------------------------------------------ panel B plot
# Point labels placed manually (no ggrepel): offsets in data units, chosen
# after inspecting the rendered figure so that labels do not overlap.
nud <- rbind(
  data.table(cohort = "PheWeb 411.4",
             list_name = c("Discovery", "Degree-only", "TOP_LOCI", "Hubs",
                           "NOTEXT_HUBS", "L2G", "LOCUS_HUBS", "Expanded hubs"),
             dx = c( 2,  2,  2, -2, -2, -2,  0,  2),
             dy = c( 0,  3, -3,  3,  3, -3, -4, -4),
             hj = c( 0,  0,  0,  1,  1,  1,  0.5, 0)),
  data.table(cohort = "FinnGen R13",
             list_name = c("Discovery", "Degree-only", "TOP_LOCI", "Hubs",
                           "NOTEXT_HUBS", "L2G", "LOCUS_HUBS", "Expanded hubs"),
             dx = c( 2,  2,  2, -2, -2, -2,  1.5, -2),
             dy = c( 0,  1, -1.5, 2.5, 0.8, -2.5, -4.5, 0),
             hj = c( 0,  0,  0,  1,  1,  1,  0,  1)))
B <- merge(B, nud, by = c("cohort", "list_name"))
stopifnot(nrow(B) == 2 * length(listB))
B[, cohort := factor(cohort, levels = cohort_levels)]
B[, list_name := factor(list_name, levels = listB)]
xlim_b <- c(0, max(75, ceiling(max(B$coverage) / 25) * 25))
ylim_b <- c(0, max(60, ceiling(max(B$yield) / 20) * 20))
pB <- ggplot(B, aes(x = coverage, y = yield)) +
  geom_point(aes(colour = list_name), size = 2.2, stroke = 0.7, shape = 16) +
  geom_text(aes(x = coverage + dx, y = yield + dy, label = list_name,
                colour = list_name, hjust = hj),
            size = 7 / .pt, family = base_family, show.legend = FALSE) +
  facet_wrap(~ cohort, nrow = 1) +
  scale_colour_manual(values = list_cols, guide = "none") +
  scale_x_continuous(limits = xlim_b, breaks = seq(0, 100, 25)) +
  scale_y_continuous(limits = ylim_b, breaks = seq(0, 100, 20)) +
  labs(x = "Coverage of regional-positive loci (%)",
       y = "Positive yield (%)", tag = "B") +
  theme_fig()

build <- function() {
  gA <- ggplotGrob(pA); gB <- ggplotGrob(pB)
  arrangeGrob(gA, gB, ncol = 1, heights = c(2.45, 1))
}
save_fig(build, "Figure_4", 174, 225)
check_text("Figure 4", build)

write_checks("Figure 4", extra_lines = c(
  "Scope: full assessable non-control sets (PheWeb 266, FinnGen 263), ±500 kb, primary prior; list minus DISCOVERY coverage contrasts, except UNION minus DISCOVERY_U (locus_aware_coverage_contrasts.csv). EXPONLY_HUBS is not plotted.",
  "Filled points: lower limit > 0 or upper limit < 0 (an interval ending exactly at 0 includes zero).",
  sprintf("numbers_for_text.tsv entries matched to plotted panel A cells: %d.", n_ntt_A),
  sprintf("Intervals excluding zero (%d of %d): %s.", nrow(excl_tab), nrow(A),
          paste(excl_tab[, sprintf("%s, %s, %s: %+.1f (%.1f to %.1f)", list_name, cohort,
                                   gsub("\n", " ", outcome_lab[as.character(outcome)]), diff, lo, hi)],
                collapse = "; ")),
  sprintf("Panel B (regional): %s.", paste(B[order(cohort, list_name), sprintf("%s %s coverage %d/%d = %.1f%%, yield %d/%d = %.1f%%",
                                                    cohort, list_name, covered, pos, coverage, covered, rep, yield)],
                                         collapse = "; "))))
