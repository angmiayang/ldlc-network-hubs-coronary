# fig6_evidence_matrix.R
# Figure 6. Evidence at the LDL-C loci colocalising in both cohorts.
# Input: evidence_loci_coloc_both_cohorts.csv (one row per locus and gene),
#        plus list_membership.csv, integrated_candidates_network_ranks.csv and
#        leads_and_windows.csv for the row-label rule shared with Figure 3.
# Cross-checks: coloc_diagnostics.csv (locus PP.H4 and lead direction),
#        numbers_for_text.tsv.
# Locus-level summary of gene-level rows (descriptive, no ranking):
#   present  = at least one gene at the locus has the evidence;
#   not met  = completed tests or criteria at the locus, none positive;
#   no data  = no gene had a valid test, or the source reported nothing
#              (absent evidence is never shown as negative).
# Dagger after a row label: the nominal lead-sign criterion was not met in
# either cohort (LDL-C-raising allele not associated with higher coronary
# odds); it is not a post hoc mark.

current_script <- "fig6_evidence_matrix.R"
source("fig_common.R")

ev0 <- read_export("evidence_loci_coloc_both_cohorts.csv")
cd  <- read_export("coloc_diagnostics.csv")
loc_col <- "LDL-C locus"
loci <- sort(unique(ev0[[loc_col]]))
mem <- load_membership()

# ------------------------------------------------------------ helpers
by_locus <- function(f) sapply(loci, function(L) f(ev0[get(loc_col) == L]))
first_num <- function(d, col) num(d[[col]][1])

st_present <- "Evidence present or criterion met"
st_neg     <- "Assessed, criterion not met"
st_na      <- "Not assessed or not reported (no data)"

# ------------------------------------------------- locus-level evidence
ev <- list()
add_ev <- function(col, state, txt) {
  ev[[length(ev) + 1]] <<- data.table(locus = loci, col = col, state = state, txt = txt)
}
fmt_pp <- function(x) ifelse(x >= 0.9995, ">0.999", sprintf("%.3f", x))

pp_pw <- by_locus(function(d) first_num(d, "PheWeb primary colocalisation PP.H4"))
pp_fg <- by_locus(function(d) first_num(d, "FinnGen primary colocalisation PP.H4"))
add_ev("coloc_pw", ifelse(pp_pw >= 0.80, st_present, st_neg), fmt_pp(pp_pw))
add_ev("coloc_fg", ifelse(pp_fg >= 0.80, st_present, st_neg), fmt_pp(pp_fg))

ls_pw <- by_locus(function(d) d[["PheWeb nominal lead-sign criterion met"]][1])
ls_fg <- by_locus(function(d) d[["FinnGen nominal lead-sign criterion met"]][1])
add_ev("sign_pw", ifelse(ls_pw == "Yes", st_present, st_neg), ifelse(ls_pw == "Yes", "met", "not met"))
add_ev("sign_fg", ifelse(ls_fg == "Yes", st_present, st_neg), ifelse(ls_fg == "Yes", "met", "not met"))

n_genes <- by_locus(nrow)

top_l2g <- by_locus(function(d) {
  r <- d[`Highest L2G gene in this window` == "Yes"]
  if (nrow(r) != 1) return(NA_character_)
  r[["Gene symbol"]]
})
top_l2g_score <- by_locus(function(d) {
  r <- d[`Highest L2G gene in this window` == "Yes"]
  if (nrow(r) != 1) return(NA_real_)
  num(r[["Maximum published L2G score for this locus and gene"]])
})
add_ev("l2g", ifelse(is.na(top_l2g), st_na, st_present),
       ifelse(is.na(top_l2g), "", sprintf("%.2f", top_l2g_score)))

eq_k <- by_locus(function(d) sum(d[["Any liver eQTL pair meets the method threshold"]] == "yes"))
eq_rows <- by_locus(function(d) sum(d[["GTEx v10 liver eQTL colocalisation availability"]] ==
                                      "qualifying row present"))
add_ev("eqtl", ifelse(eq_k > 0, st_present, ifelse(eq_rows > 0, st_neg, st_na)),
       ifelse(eq_k > 0, sprintf("%d gene%s", eq_k, ifelse(eq_k == 1, "", "s")), ""))

px_valid <- by_locus(function(d) sum(d[["Liver S-PrediXcan model status"]] == "valid"))
px_pass  <- by_locus(function(d) sum(d[["Liver S-PrediXcan model status"]] == "valid" &
                                       d[["Liver S-PrediXcan meets the adjusted threshold"]] == "Yes"))
add_ev("spx", ifelse(px_pass > 0, st_present, ifelse(px_valid > 0, st_neg, st_na)),
       ifelse(px_valid > 0, sprintf("%d/%d", px_pass, px_valid), ""))

bd_k <- by_locus(function(d) sum(d[["Reported LDL-C rare-variant burden evidence"]] == "reported"))
add_ev("burden", ifelse(bd_k > 0, st_present, st_na),
       ifelse(bd_k > 0, sprintf("%d gene%s", bd_k, ifelse(bd_k == 1, "", "s")), ""))

ms_col <- "Mouse cholesterol phenotype status across branches"
mo_yes <- by_locus(function(d) sum(d[[ms_col]] == "yes"))
mo_tested <- by_locus(function(d) sum(d[[ms_col]] %in% c("yes", "no")))
add_ev("mouse", ifelse(mo_yes > 0, st_present, ifelse(mo_tested > 0, st_neg, st_na)),
       ifelse(mo_tested > 0, sprintf("%d/%d", mo_yes, mo_tested), ""))

ch_k <- by_locus(function(d) sum(d[["ChEMBL mechanism and phase availability"]] == "reported"))
ch_phase <- by_locus(function(d) {
  ph <- num(d[["Highest phase, any indication"]])
  if (all(is.na(ph))) NA_integer_ else as.integer(max(ph, na.rm = TRUE))
})
# The gene carrying the highest phase is named in the cell, because it need not be the row-label gene
# (L101: PLG phase 4, LPA phase 3). Phases are for any indication, not LDL-C lowering.
ch_gene <- by_locus(function(d) {
  ph <- num(d[["Highest phase, any indication"]])
  if (all(is.na(ph))) return(NA_character_)
  paste(d[["Gene symbol"]][!is.na(ph) & ph == max(ph, na.rm = TRUE)], collapse = ", ")
})
add_ev("chembl", ifelse(ch_k > 0, st_present, st_na),
       ifelse(ch_k > 0, paste("phase", ch_phase), ""))

ev <- rbindlist(ev)

# Shortlist representation from the export membership flags
rep_cols <- c("Hubs" = "Gene in HUBS", "Discovery" = "Gene in DISCOVERY",
              "TOP_LOCI" = "Gene in TOP_LOCI", "Degree-only" = "Gene in DEGREE",
              "L2G" = "Gene in L2G")
rp <- rbindlist(lapply(names(rep_cols), function(ln)
  data.table(locus = loci, list_name = ln,
             represented = by_locus(function(d) any(d[[rep_cols[ln]]] == "Yes")))))

# ------------------------------------------------------------- checks
ef <- "evidence_loci_coloc_both_cohorts.csv"
add_check("Loci in the export", length(loci),
          num(ntt_value("coloc_diagnostics.csv", row = "107", column = "Value")),
          sprintf("%s '%s'", ef, loc_col),
          "numbers_for_text.tsv (coloc_diagnostics.csv 'Positive in both cohorts')")
add_check("Loci equal coloc_diagnostics.csv 'Positive in both cohorts' (shared set, 500 kb, primary)", length(loci),
          cd[`Diagnostic group` == "Shared-set agreement" & Statistic == "Positive in both cohorts" &
               `Window half-width in kilobases` == "500" & `Prior setting` == "Primary", num(Value)],
          ef, "coloc_diagnostics.csv")
add_check("Locus-gene rows", nrow(ev0), num(ntt_value(ef, check = "Count locus–gene rows.")),
          sprintf("%s rows", ef), "numbers_for_text.tsv")
add_check("PheWeb PP.H4 >= 0.80 at all loci", all(pp_pw >= 0.80), TRUE,
          sprintf("%s 'PheWeb primary colocalisation PP.H4'", ef), "export scope")
add_check("FinnGen PP.H4 >= 0.80 at all loci", all(pp_fg >= 0.80), TRUE,
          sprintf("%s 'FinnGen primary colocalisation PP.H4'", ef), "export scope")
add_check("One PP.H4 and lead-sign value per locus (constant across gene rows)",
          all(by_locus(function(d) uniqueN(d[, .(`PheWeb primary colocalisation PP.H4`,
                                                  `FinnGen primary colocalisation PP.H4`,
                                                  `PheWeb nominal lead-sign criterion met`,
                                                  `FinnGen nominal lead-sign criterion met`)]) == 1)),
          TRUE, ef, "internal consistency")
cdl <- cd[`Diagnostic group` == "Locus evidence" & `Window half-width in kilobases` == "500" &
            `Prior setting` == "Primary"]
for (co in c("PheWeb 411.4", "FinnGen R13")) {
  pp <- if (co == "PheWeb 411.4") pp_pw else pp_fg
  ref <- cdl[`Coronary cohort` == co & Statistic == "PP.H4", setNames(num(Value), `Locus ID`)]
  add_check(sprintf("%s PP.H4 at all loci equals coloc_diagnostics.csv (500 kb, primary)", co),
            all(abs(pp - ref[loci]) < 1e-12), TRUE, ef, "coloc_diagnostics.csv 'Locus evidence'")
}
opp <- loci[ls_pw == "No" & ls_fg == "No"]
opp_cd <- loci[sapply(loci, function(L)
  all(cdl[`Locus ID` == L & Statistic == "Opposite coronary lead direction", Value] == "1"))]
add_check("Loci failing nominal lead sign in both cohorts (dagger)", length(opp),
          num(ntt_value(ef, check = "Count distinct shared colocalisation loci with both nominal sign flags off.")),
          sprintf("%s lead-sign columns = No", ef), "numbers_for_text.tsv")
add_check("Dagger loci have opposite coronary lead direction in both cohorts in coloc_diagnostics.csv",
          paste(opp, collapse = ","), paste(opp_cd, collapse = ","), ef, "coloc_diagnostics.csv")
add_check("Loci failing lead sign in exactly one cohort", sum(xor(ls_pw == "No", ls_fg == "No")), 0,
          sprintf("%s lead-sign columns", ef), "design (dagger requires both)")
eq_genes <- ev0[`Any liver eQTL pair meets the method threshold` == "yes",
                paste(sort(unique(paste(get(loc_col), `Gene symbol`))), collapse = ",")]
add_check("Liver eQTL rows present only where the threshold is met",
          all(ev0[`GTEx v10 liver eQTL colocalisation availability` == "qualifying row present",
                  `Any liver eQTL pair meets the method threshold`] == "yes"), TRUE, ef,
          "export columns (cells read 'present' when met)")
add_check("Valid liver S-PrediXcan tests (all rows)", sum(px_valid),
          num(ntt_value(ef, check = "Count rows with Liver S-PrediXcan model status equal to valid.")),
          sprintf("%s 'Liver S-PrediXcan model status' = valid", ef), "numbers_for_text.tsv")
add_check("Liver S-PrediXcan tests meeting the adjusted threshold", sum(px_pass),
          num(ntt_value(ef, check = "Count rows with Liver S-PrediXcan meets the adjusted threshold equal to Yes.")),
          sprintf("%s threshold column = Yes (valid models)", ef), "numbers_for_text.tsv")
add_check("Genes with reported LDL-C burden evidence", sum(bd_k),
          num(ntt_value(ef, check = "Count distinct genes with Reported LDL-C rare-variant burden evidence equal to reported.")),
          sprintf("%s burden column = reported", ef), "numbers_for_text.tsv")
add_check("Genes with a mouse cholesterol phenotype", sum(mo_yes),
          num(ntt_value(ef, check = "Count distinct genes with Mouse cholesterol phenotype status across branches equal to yes.")),
          sprintf("%s mouse column = yes", ef), "numbers_for_text.tsv")
add_check("Genes appear once per locus", nrow(unique(ev0[, .(get(loc_col), `Stable Ensembl gene ID`)])),
          nrow(ev0), ef, "export scope (one row per locus and gene)")
add_check("Genes that are targets of an approved LDL-C-lowering drug", sum(ev0[["Approved LDL-C-lowering drug target"]] == "Yes"), 0,
          sprintf("%s 'Approved LDL-C-lowering drug target'", ef), "legend statement")
add_check("ChEMBL cells name the gene carrying the highest phase (L037, L101, L186)",
          paste(ch_gene[c("L037", "L101", "L186")], collapse = ","), "FN1,PLG,MAPKAPK5",
          sprintf("%s 'Highest phase, any indication'", ef), "export rows")
add_check("Loci with a ChEMBL mechanism have one phase-carrying gene named", all(!grepl(",", na.omit(ch_gene))) && sum(!is.na(ch_gene)) == sum(ch_k > 0), TRUE,
          ef, "internal consistency")
add_check("Highest-L2G gene recorded at every locus", sum(!is.na(top_l2g)), length(loci),
          sprintf("%s 'Highest L2G gene in this window'", ef), "export scope")
# Representation from export flags equals the list_membership.csv rule used in Figure 3
rp_alt <- unique(mem[list_name %in% names(rep_cols) & locus %in% loci, .(locus, list_name)])
rp_alt[, represented := TRUE]
cmp <- merge(rp, rp_alt, by = c("locus", "list_name"), all.x = TRUE, suffixes = c("", "_lm"))
cmp[is.na(represented_lm), represented_lm := FALSE]
add_check(sprintf("Representation from export flags equals list_membership.csv (%d locus-list cells)", nrow(cmp)),
          all(cmp$represented == cmp$represented_lm), TRUE,
          sprintf("%s and list_membership.csv", ef), "internal consistency with Figure 3")

# ------------------------------------------------------------- layout
lab_gene <- locus_label_genes(loci, mem)
row_lab <- setNames(locus_expr(loci, lab_gene[loci], ifelse(loci %in% opp, "†", "")), loci)

cols <- data.table(
  id = c("coloc_pw", "coloc_fg", "sign_pw", "sign_fg",
         "ngenes", "l2g", "eqtl", "spx", "burden", "mouse", "chembl",
         names(rep_cols)),
  head = c("PheWeb", "FinnGen", "PheWeb", "FinnGen",
           "Genes\n(n)", "Top\nL2G\ngene", "Liver\neQTL\ncoloc", "Liver\nS-PrediXcan",
           "LDL-C\nburden", "Mouse\ncholesterol", "ChEMBL\nphase, any\nindication",
           names(rep_cols)),
  w = c(1.1, 1.1, 1.1, 1.1, 0.7, 1.2, 1.15, 1.5, 1.05, 1.45, 1.6, rep(0.55, 5)),
  grp = c(rep(1, 4), rep(2, 7), rep(3, 5)))
gap <- 0.3
cols[, x := {
  xs <- numeric(.N); pos <- 0
  for (i in seq_len(.N)) {
    if (i > 1 && grp[i] != grp[i - 1]) pos <- pos + gap
    xs[i] <- pos + w[i] / 2; pos <- pos + w[i]
  }
  xs
}]
grp_lab <- cols[, .(xmin = min(x - w / 2), xmax = max(x + w / 2)), by = grp]
# Group headers on two lines so each stays within its own column group
grp_lab[, txt := c("Coronary colocalisation\nand lead direction",
                   "Gene-level evidence\nat the locus", "Shortlists")]
# spanning sub-headers within the coronary block
span <- data.table(
  xmin = c(cols[id == "coloc_pw", x - w / 2], cols[id == "sign_pw", x - w / 2]),
  xmax = c(cols[id == "coloc_fg", x + w / 2], cols[id == "sign_fg", x + w / 2]),
  txt = c("Coloc PP.H4", "Lead sign, P < 0.05"))

yrow <- setNames(rev(seq_along(loci)), loci)
tiles <- merge(ev, cols[, .(col = id, x, w)], by = "col")
tiles[, y := yrow[locus]]
tiles[, state := factor(state, levels = c(st_present, st_neg, st_na))]
tiles[, txt_col := ifelse(state == st_present, "white", "black")]
ng <- data.table(locus = loci, x = cols[id == "ngenes", x], y = yrow[loci],
                 txt = as.character(n_genes))
l2g_gene <- data.table(locus = loci, x = cols[id == "l2g", x], y = yrow[loci],
                       gene = top_l2g)
ch_lab <- data.table(locus = loci, x = cols[id == "chembl", x], y = yrow[loci],
                     gene = ch_gene)[!is.na(gene)]
rep_t <- merge(rp, cols[, .(list_name = id, x, w)], by = "list_name")
rep_t[, y := yrow[locus]]

fs <- 7 / .pt
state_fill <- setNames(c("#4D4D4D", "white", col_absent), c(st_present, st_neg, st_na))
hdr_y <- length(loci) + 0.6      # bottom of column headers
grp_y <- hdr_y + 2.1             # group rule
p <- ggplot() +
  geom_tile(data = tiles, aes(x = x, y = y, width = w * 0.94, fill = state),
            height = 0.88, colour = "grey55", linewidth = 0.25) +
  geom_text(data = tiles[!col %in% c("l2g", "chembl")], aes(x = x, y = y, label = txt, colour = txt_col),
            size = fs, family = base_family) +
  geom_text(data = ch_lab, aes(x = x, y = y + 0.18, label = gene), colour = "white",
            size = fs, family = base_family, fontface = "italic") +
  geom_text(data = tiles[col == "chembl"], aes(x = x, y = y - 0.2, label = txt),
            colour = "white", size = fs, family = base_family) +
  geom_text(data = l2g_gene, aes(x = x, y = y + 0.18, label = gene), colour = "white",
            size = fs, family = base_family, fontface = "italic") +
  geom_text(data = tiles[col == "l2g"], aes(x = x, y = y - 0.2, label = txt),
            colour = "white", size = fs, family = base_family) +
  geom_text(data = ng, aes(x = x, y = y, label = txt), size = fs,
            family = base_family, colour = "grey20") +
  geom_tile(data = rep_t, aes(x = x, y = y, width = w * 0.9), height = 0.88,
            fill = "white", colour = "grey55", linewidth = 0.25)
for (ln in names(rep_cols)) {
  p <- p + geom_tile(data = rep_t[list_name == ln & represented == TRUE],
                     aes(x = x, y = y, width = w * 0.9), height = 0.88,
                     fill = unname(list_cols[ln]), colour = "grey55", linewidth = 0.25)
}
p <- p +
  geom_text(data = cols[grp < 3], aes(x = x, y = hdr_y, label = head), vjust = 0,
            size = fs, family = base_family, lineheight = 0.88) +
  geom_segment(data = span, aes(x = xmin + 0.08, xend = xmax - 0.08,
                                y = hdr_y + 0.52, yend = hdr_y + 0.52),
               linewidth = 0.25, colour = "grey45") +
  geom_text(data = span, aes(x = (xmin + xmax) / 2, y = hdr_y + 0.6, label = txt),
            vjust = 0, size = fs, family = base_family) +
  geom_text(data = cols[grp == 3], aes(x = x, y = hdr_y, label = head), angle = 90,
            hjust = 0, vjust = 0.5, size = fs, family = base_family) +
  geom_segment(data = grp_lab, aes(x = xmin + 0.05, xend = xmax - 0.05,
                                   y = grp_y, yend = grp_y),
               linewidth = 0.3, colour = "grey30") +
  geom_text(data = grp_lab, aes(x = (xmin + xmax) / 2, y = grp_y + 0.1, label = txt),
            vjust = 0, size = 7.5 / .pt, family = base_family, fontface = "bold", lineheight = 0.9) +
  scale_fill_manual(values = state_fill, name = NULL, drop = FALSE) +
  scale_colour_identity() +
  scale_y_continuous(breaks = yrow[loci], labels = parse(text = row_lab[loci]),
                     expand = c(0, 0), limits = c(0.45, grp_y + 1.05)) +
  scale_x_continuous(expand = c(0.004, 0.004)) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = NULL) +
  guides(fill = guide_legend(nrow = 1, override.aes = list(colour = "grey55"))) +
  theme_fig() +
  theme(panel.grid = element_blank(), panel.border = element_blank(),
        axis.text.x = element_blank(), axis.ticks = element_blank(),
        axis.text.y = element_text(size = 7, hjust = 0, margin = margin(r = 2)),
        legend.position = "bottom", legend.key.size = unit(3, "mm"),
        legend.margin = margin(0, 0, 0, 0), plot.margin = margin(3, 4, 2, 3))

save_fig(function() ggplotGrob(p), "Figure_6", 174, 100)
check_text("Figure 6", function() ggplotGrob(p), allow = "†")

cell_txt <- dcast(ev, locus ~ col, value.var = "txt")
write_checks("Figure 6", extra_lines = c(
  "Locus-level summaries of gene rows; present/not met/no data as defined in the script header.",
  sprintf("Row label genes: %s. Dagger: nominal lead-sign criterion not met in either cohort (%s).",
          paste(sprintf("%s %s", loci, lab_gene[loci]), collapse = "; "), paste(opp, collapse = ", ")),
  sprintf("Top L2G gene and score: %s.", paste(sprintf("%s %s %.2f", loci, top_l2g, top_l2g_score), collapse = "; ")),
  sprintf("Genes per locus: %s.", paste(sprintf("%s %d", loci, n_genes), collapse = "; ")),
  sprintf("Liver eQTL colocalisation genes: %s.", eq_genes),
  sprintf("Shortlist cells represented: %s.", paste(rp[represented == TRUE, sprintf("%s %s", locus, list_name)], collapse = "; ")),
  sprintf("Cell text by locus: %s.", paste(apply(cell_txt, 1, function(r) paste(r, collapse = "|")), collapse = "; "))))
