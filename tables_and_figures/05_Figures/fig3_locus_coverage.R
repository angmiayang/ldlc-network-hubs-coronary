# fig3_locus_coverage.R
# Figure 3. Regional coronary-positive LDL-C loci represented by five 53-gene
# lists (panel A) and overlap of Hubs and Discovery (panel B).
# Inputs: regional_evidence_hub_lists.csv (per-locus regional assessment,
#         reserved controls, HUBS and DISCOVERY representation flags),
#         list_membership.csv (memberships and 'Linked LDL-C loci'),
#         integrated_candidates_network_ranks.csv and leads_and_windows.csv
#         (row-label tie rule only).
# Cross-checks: coverage_yield_contrasts_main.csv, comparator_coverage_contrasts.csv,
#         locus_aware_coverage_contrasts.csv, primary_mcnemar.csv,
#         numbers_for_text.tsv.
# Scope: ±500 kb windows, regional rule P < 5e-8, full assessable non-control
#        sets (PheWeb 266 loci, FinnGen 263 loci).

current_script <- "fig3_locus_coverage.R"
source("fig_common.R")

re  <- read_export("regional_evidence_hub_lists.csv")
mem <- load_membership()
cy  <- read_export("coverage_yield_contrasts_main.csv")
cc  <- read_export("comparator_coverage_contrasts.csv")
lc  <- read_export("locus_aware_coverage_contrasts.csv")
mc  <- read_export("primary_mcnemar.csv")

cohorts <- c("PheWeb 411.4", "FinnGen R13")
assess_col <- c("PheWeb 411.4" = "PheWeb regional assessment",
                "FinnGen R13" = "FinnGen regional assessment")
st_pos <- "Regional positive"
st_neg <- "Below regional evidence threshold"

ctrl <- re[nzchar(`Reserved control gene`), `Locus ID`]
pos <- rbindlist(lapply(cohorts, function(co) {
  v <- re[[assess_col[co]]]
  nonctrl <- !re[["Locus ID"]] %in% ctrl
  data.table(cohort = co,
             locus = re[["Locus ID"]][v == st_pos & nonctrl],
             n_assessable = sum(v %in% c(st_pos, st_neg) & nonctrl))
}))

rep_tab <- unique(mem[list_name %in% five_lists, .(list_name, locus)])
grid_dt <- CJ(cohort = cohorts, locus = unique(pos$locus), list_name = five_lists)
grid_dt <- merge(grid_dt, pos[, .(cohort, locus)], by = c("cohort", "locus"))
grid_dt[, represented := paste(list_name, locus) %in%
          paste(rep_tab$list_name, rep_tab$locus)]

# ----------------------------------------------------------- checks
n_pos <- pos[, .N, by = cohort]
reg_main <- cy[`Assessable set` == "Full assessable set" &
                 `Coronary evidence rule` == "Regional coronary evidence" &
                 `Window half-width in kilobases` == "500"]
for (co in cohorts) {
  add_check(sprintf("%s assessable non-control loci", co),
            unique(pos[cohort == co, n_assessable]),
            unique(reg_main[`Coronary cohort` == co, num(`Assessable loci`)]),
            "regional_evidence_hub_lists.csv assessment (positive or below threshold), controls excluded",
            "coverage_yield_contrasts_main.csv 'Assessable loci'")
  add_check(sprintf("%s regional-positive loci (rows)", co), n_pos[cohort == co, N],
            unique(reg_main[`Coronary cohort` == co, num(`Positive loci`)]),
            "regional_evidence_hub_lists.csv assessment = Regional positive, controls excluded",
            "coverage_yield_contrasts_main.csv 'Positive loci'")
}
add_check("PheWeb positives equal the manuscript value", n_pos[cohort == "PheWeb 411.4", N], 14,
          "regional_evidence_hub_lists.csv", "manuscript")
add_check("FinnGen positives equal the manuscript value", n_pos[cohort == "FinnGen R13", N], 36,
          "regional_evidence_hub_lists.csv", "manuscript")

tot <- grid_dt[, .(covered = sum(represented)), by = .(cohort, list_name)]
name_to_code <- setNames(names(code_to_name), code_to_name)
for (co in cohorts) for (ln in five_lists) {
  code <- name_to_code[[ln]]
  if (ln == "L2G") {
    expv <- cc[`Coronary cohort` == co & `Assessable set` == "Full assessable set" &
                 `Coronary outcome` == "Regional coronary evidence" & Metric == "Coverage" &
                 `Test list` == "L2G" & `Reference list` == "DISCOVERY",
               num(`Test list covered positives`)]
    src <- "comparator_coverage_contrasts.csv 'Test list covered positives'"
  } else {
    expv <- reg_main[`Coronary cohort` == co & `Shortlist code` == code,
                     num(`Represented positive loci`)]
    src <- "coverage_yield_contrasts_main.csv 'Represented positive loci'"
  }
  add_check(sprintf("%s: %s covered regional positives", co, ln),
            tot[cohort == co & list_name == ln, covered], expv,
            "list_membership.csv 'Linked LDL-C loci' x regional_evidence_hub_lists.csv positives", src)
}
# Cross-check list representation against the per-locus flags of the regional export.
for (pair in list(c("Discovery", "Represented by DISCOVERY"),
                  c("Hubs", "Represented by HUBS"),
                  c("Expanded hubs", "Represented by EXPANDED_HUBS"))) {
  a <- sort(unique(mem[list_name == pair[1], locus]))
  b <- sort(re[yes(get(pair[2])), `Locus ID`])
  add_check(sprintf("%s represented loci: list_membership.csv equals regional_evidence_hub_lists.csv '%s'",
                    pair[1], pair[2]), identical(a, b), TRUE,
            "list_membership.csv and regional_evidence_hub_lists.csv", "internal consistency")
}

# Panel B categories
ov <- dcast(grid_dt[list_name %in% c("Hubs", "Discovery")],
            cohort + locus ~ list_name, value.var = "represented")
setnames(ov, c("Hubs", "Discovery"), c("hub", "disc"))
cat_levels <- c("Hubs only", "Hubs and Discovery", "Discovery only", "Neither list")
ov[, category := fifelse(hub & disc, cat_levels[2],
                 fifelse(hub, cat_levels[1],
                 fifelse(disc, cat_levels[3], cat_levels[4])))]
ov[, category := factor(category, levels = cat_levels)]
ovn <- ov[, .N, by = .(cohort, category)]
ovn <- merge(CJ(cohort = cohorts, category = factor(cat_levels, levels = cat_levels)),
             ovn, by = c("cohort", "category"), all.x = TRUE)
ovn[is.na(N), N := 0L]
either <- ov[, .(either = sum(hub | disc), n = .N), by = cohort]

# Expected values: manuscript text, numbers_for_text.tsv (hub_discovery_positive_locus_overlap.tsv
# rows 2-15 = PheWeb, 316-351 = FinnGen), primary_mcnemar.csv (PheWeb).
ov_src <- "hub_discovery_positive_locus_overlap.tsv"
ov_rows <- c("PheWeb 411.4" = "2-15", "FinnGen R13" = "316-351")
ov_grp <- c("Hubs only" = "hubs_only", "Discovery only" = "discovery_only",
            "Hubs and Discovery" = "both")
for (co in cohorts) for (k in names(ov_grp)) {
  add_check(sprintf("%s: %s", co, k), ovn[cohort == co & category == k, N],
            ntt_value(ov_src, row = ov_rows[[co]],
                      check = sprintf("Count rows in the %s representation group.", ov_grp[[k]])),
            "list_membership.csv x regional_evidence_hub_lists.csv (panel B)",
            sprintf("numbers_for_text.tsv (%s rows %s)", ov_src, ov_rows[[co]]))
}
for (co in cohorts) {
  add_check(sprintf("%s: either list", co), either[cohort == co, either],
            ntt_value(ov_src, row = ov_rows[[co]],
                      check = "Count rows in the either representation group."),
            "list_membership.csv x regional_evidence_hub_lists.csv",
            sprintf("numbers_for_text.tsv (%s rows %s)", ov_src, ov_rows[[co]]))
}
pw_mc <- mc[`Coronary cohort` == "PheWeb 411.4" & `Test shortlist` == "HUBS" &
              `Reference shortlist` == "DISCOVERY"]
add_check("PheWeb panel B counts equal primary_mcnemar.csv (both; hubs only; discovery only; neither)",
          {
            v <- setNames(ovn[cohort == "PheWeb 411.4", N],
                          as.character(ovn[cohort == "PheWeb 411.4", category]))
            paste(v[c("Hubs and Discovery", "Hubs only", "Discovery only", "Neither list")],
                  collapse = "; ")
          },
          paste(pw_mc[["Covered by both lists"]], pw_mc[["Covered by test list only"]],
                pw_mc[["Covered by reference list only"]], pw_mc[["Covered by neither list"]], sep = "; "),
          "list_membership.csv x regional_evidence_hub_lists.csv", "primary_mcnemar.csv")
expected_ov <- list("PheWeb 411.4" = c("Hubs and Discovery" = 5, "Hubs only" = 2, "Discovery only" = 2))
for (k in names(expected_ov[[1]]))
  add_check(sprintf("PheWeb %s equals the manuscript value", k),
            ovn[cohort == "PheWeb 411.4" & category == k, N], expected_ov[[1]][[k]],
            "panel B", "manuscript")
add_check("PheWeb either list equals the manuscript value (9 of 14)",
          sprintf("%d of %d", either[cohort == "PheWeb 411.4", either], either[cohort == "PheWeb 411.4", n]),
          "9 of 14", "panel B", "manuscript")
add_check("FinnGen either list equals the manuscript value (16 of 36)",
          sprintf("%d of %d", either[cohort == "FinnGen R13", either], either[cohort == "FinnGen R13", n]),
          "16 of 36", "panel B", "manuscript")
for (co in cohorts) {
  add_check(sprintf("%s: either list equals UNION covered positives", co),
            either[cohort == co, either],
            lc[`Row type` == "List estimate" & Cohort == co & Shortlist == "UNION" &
                 `Coronary outcome` == "Regional coronary evidence" & Metric == "Coverage",
               num(`Shortlist covered positives`)],
            "panel B", "locus_aware_coverage_contrasts.csv UNION list estimate")
}
add_check("All regional positives are assessable in both cohorts",
          all(yes(re[`Locus ID` %in% pos$locus, `Assessable in both cohorts`])), TRUE,
          "regional_evidence_hub_lists.csv 'Assessable in both cohorts'",
          "regional_evidence_hub_lists.csv")
both_cohorts <- intersect(pos[cohort == "PheWeb 411.4", locus], pos[cohort == "FinnGen R13", locus])
add_check("Hubs represent loci positive in both cohorts",
          sum(both_cohorts %in% mem[list_name == "Hubs", locus]),
          ntt_value("regional_evidence_hub_lists.csv",
                    check = "Count shared non-control HUBS loci with regional evidence in both cohorts."),
          "regional_evidence_hub_lists.csv x list_membership.csv", "numbers_for_text.tsv")

# ----------------------------------------------------------- labels
all_loci <- sort(unique(pos$locus))
lab_gene <- locus_label_genes(all_loci, mem)

# ----------------------------------------------------------- panel A
row_h <- 3.3   # mm per locus row
make_block <- function(co, tag) {
  d <- copy(grid_dt[cohort == co])
  loci <- sort(unique(d$locus))
  d[, row := factor(locus, levels = c(rev(loci), "Covered"))]
  d[, fillc := ifelse(represented, unname(list_cols[list_name]), "white")]
  d[, list_name := factor(list_name, levels = five_lists)]
  totd <- tot[cohort == co]
  totd[, `:=`(row = factor("Covered", levels = levels(d$row)),
              list_name = factor(list_name, levels = five_lists),
              txt = sprintf("%d/%d", covered, length(loci)))]
  labs_expr <- c(setNames(locus_expr(loci, lab_gene[loci]), loci),
                 Covered = '"Covered"')
  ggplot(d, aes(x = list_name, y = row)) +
    geom_tile(aes(fill = fillc), colour = "grey55", linewidth = 0.25,
              width = 0.92, height = 0.86) +
    geom_text(data = totd, aes(label = txt), size = 7 / .pt,
              family = base_family, fontface = "bold") +
    geom_hline(yintercept = length(loci) + 0.5, colour = "grey40",
               linewidth = 0.3) +
    scale_fill_identity() +
    scale_x_discrete(position = "top", expand = c(0, 0)) +
    scale_y_discrete(labels = parse(text = labs_expr[levels(d$row)]),
                     expand = c(0, 0.5)) +
    labs(x = NULL, y = NULL, tag = tag,
         title = sprintf("%s, %d regional positives", co, length(loci))) +
    theme_fig() +
    theme(panel.grid = element_blank(), panel.border = element_blank(),
          axis.ticks = element_blank(),
          axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0,
                                         size = 7),
          axis.text.y = element_text(size = 7, hjust = 0,
                                     margin = margin(r = 3)),
          plot.title = element_text(size = 7.5, face = "bold",
                                    margin = margin(0, 0, 2, 0)),
          plot.title.position = "plot")
}

# Fix the panel height to an absolute size so tiles are identical in both
# blocks: (number of loci + 1 total row + 1 expansion) x row_h.
fix_panel_height <- function(p, nrow_tiles) {
  gt <- ggplotGrob(p)
  pr <- unique(gt$layout$t[grepl("^panel", gt$layout$name)])
  gt$heights[pr] <- unit((nrow_tiles + 1) * row_h, "mm")
  pc <- unique(gt$layout$l[grepl("^panel", gt$layout$name)])
  gt$widths[pc] <- unit(5 * 8.2, "mm")
  gt
}

# ----------------------------------------------------------- panel B
ovn[, cohort_lab := factor(sprintf("%s\n(%d positives)", cohort,
                                   n_pos[match(ovn$cohort, n_pos$cohort), N]),
                           levels = rev(sprintf("%s\n(%d positives)", cohorts,
                                                n_pos[match(cohorts, n_pos$cohort), N])))]
fill_b <- c("Hubs only" = unname(list_cols["Hubs"]),
            "Hubs and Discovery" = col_both,
            "Discovery only" = unname(list_cols["Discovery"]),
            "Neither list" = "grey88")
txt_col <- c("Hubs only" = "white", "Hubs and Discovery" = "black",
             "Discovery only" = "white", "Neither list" = "black")
setorder(ovn, cohort, category)
ovn[, xend := cumsum(N), by = cohort]
ovn[, xmid := xend - N / 2]
either[, cohort_lab := factor(sprintf("%s\n(%d positives)", cohort, n),
                              levels = levels(ovn$cohort_lab))]
either[, txt := sprintf("Either list: %d of %d", either, n)]
x_max <- max(n_pos$N)
pB <- ggplot(ovn, aes(y = cohort_lab)) +
  geom_col(aes(x = N, fill = category), width = 0.6, colour = "grey30",
           linewidth = 0.2, position = position_stack(reverse = TRUE)) +
  geom_text(data = ovn[N > 0], aes(x = xmid, label = N, colour = category),
            size = 7 / .pt, family = base_family, show.legend = FALSE) +
  geom_text(data = either, aes(x = 0, label = txt), nudge_y = 0.45,
            hjust = 0, size = 7 / .pt, family = base_family) +
  scale_fill_manual(values = fill_b, breaks = cat_levels, name = NULL) +
  scale_colour_manual(values = txt_col, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.02)),
                     breaks = seq(0, 6 * ceiling(x_max / 6), 6)) +
  labs(x = "Regional-positive loci", y = NULL, tag = "B") +
  guides(fill = guide_legend(ncol = 1)) +
  theme_fig() +
  theme(panel.grid.major.y = element_blank(),
        legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        legend.key.size = unit(3, "mm"),
        axis.text.y = element_text(size = 7, hjust = 1))

# ----------------------------------------------------------- assemble
n_pw <- n_pos[cohort == "PheWeb 411.4", N]; n_fg <- n_pos[cohort == "FinnGen R13", N]
build <- function() {
  gA1 <- fix_panel_height(make_block("PheWeb 411.4", "A"), n_pw + 1)
  gA2 <- fix_panel_height(make_block("FinnGen R13", ""), n_fg + 1)
  gB <- ggplotGrob(pB)
  h1 <- convertHeight(sum(gA1$heights), "mm", valueOnly = TRUE)
  h2 <- convertHeight(sum(gA2$heights), "mm", valueOnly = TRUE)
  fig3_heights_mm <<- c(blockA_PheWeb = h1, blockA_FinnGen = h2)
  left <- arrangeGrob(gA1, gB, ncol = 1,
                      heights = unit(c(h1, h2 - h1), c("mm", "mm")))
  arrangeGrob(left, gA2, ncol = 2, widths = unit(c(92, 82), "mm"))
}
save_fig(build, "Figure_3", 174, 150)
message(sprintf("Block heights (mm): PheWeb %.1f, FinnGen %.1f",
                fig3_heights_mm[1], fig3_heights_mm[2]))
check_text("Figure 3", build)

write_checks("Figure 3", extra_lines = c(
  "Scope: ±500 kb windows, regional P < 5e-8, full assessable non-control sets; reserved controls (PCSK9 L007, HMGCR L076) excluded.",
  sprintf("Columns (panel A): %s. Covered: %s.", paste(five_lists, collapse = ", "),
          paste(sprintf("%s %s %d/%d", tot$cohort, tot$list_name, tot$covered,
                        n_pos$N[match(tot$cohort, n_pos$cohort)]), collapse = "; ")),
  sprintf("Panel B: %s.", paste(sprintf("%s %s %d", ovn$cohort, ovn$category, ovn$N), collapse = "; ")),
  sprintf("Row label genes: %s.", paste(sprintf("%s %s", names(lab_gene), lab_gene), collapse = "; "))))
