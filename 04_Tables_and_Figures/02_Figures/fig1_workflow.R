# fig1_workflow.R
# Figure 1. Study workflow, drawn with grid. Box layout and colours follow the
# v15 static image; every number printed in a box is counted or read from the
# exports and checked against the values stated in the manuscript.
# Inputs: leads_and_windows.csv (loci and windows, title block),
#         regional_evidence_hub_lists.csv (per-locus mapping and regional
#         assessment), integrated_candidates_network_ranks.csv (positional
#         nominees), list_membership.csv (DISCOVERY and HUBS),
#         string_edges.csv (connected genes), coverage_yield_contrasts_main.csv
#         (assessable and positive loci, full and shared sets).

current_script <- "fig1_workflow.R"
source("fig_common.R")

lw  <- read_export("leads_and_windows.csv")
re  <- read_export("regional_evidence_hub_lists.csv")
ic  <- read_export("integrated_candidates_network_ranks.csv")
mem <- load_membership()
se  <- read_export("string_edges.csv")
cy  <- read_export("coverage_yield_contrasts_main.csv")

# ------------------------------------------------------------ counts
n_merged  <- nrow(re)
n_mapped  <- sum(yes(re[["Mapped for nomination"]]))
n_cand    <- sum(yes(ic[["Positional nominee"]]))
n_disc    <- mem[code == "DISCOVERY", uniqueN(gene_id)]
n_conn    <- uniqueN(c(se[["First Ensembl gene ID"]], se[["Second Ensembl gene ID"]]))
n_hubs    <- mem[code == "HUBS", uniqueN(gene_id)]
ctrl      <- re[nzchar(`Reserved control gene`), `Locus ID`]
st_pos <- "Regional positive"; st_neg <- "Below regional evidence threshold"
cnt_cohort <- function(col) {
  v <- re[[col]]; nc <- !re[["Locus ID"]] %in% ctrl
  c(assess = sum(v %in% c(st_pos, st_neg) & nc), pos = sum(v == st_pos & nc))
}
pw <- cnt_cohort("PheWeb regional assessment")
fg <- cnt_cohort("FinnGen regional assessment")
nc <- !re[["Locus ID"]] %in% ctrl
n_joint <- sum(nc & re[["PheWeb regional assessment"]] %in% c(st_pos, st_neg) &
                 re[["FinnGen regional assessment"]] %in% c(st_pos, st_neg))

# ------------------------------------------------------------ checks
tb6 <- "Locus construction"; tb7 <- "Nomination"
chk <- function(desc, val, expected, exp2, src2, trace) {
  add_check(paste(desc, "(manuscript)"), val, expected, trace, "manuscript")
  add_check(paste(desc, "(second source)"), val, exp2, trace, src2)
}
chk("Merged LDL-C loci", n_merged, 274, title_int(lw, tb6, "merged loci"),
    "leads_and_windows.csv title block", "regional_evidence_hub_lists.csv rows")
chk("Mapped loci", n_mapped, 273, title_int(lw, tb6, "mapped windows"),
    "leads_and_windows.csv title block", "regional_evidence_hub_lists.csv 'Mapped for nomination' = Yes")
add_check("Mapped loci equal leads_and_windows.csv rows", n_mapped, nrow(lw),
          "regional_evidence_hub_lists.csv", "leads_and_windows.csv rows")
chk("Positional candidate genes", n_cand, 575, title_int(lw, tb7, "distinct positional candidates"),
    "leads_and_windows.csv title block", "integrated_candidates_network_ranks.csv 'Positional nominee' = Yes")
mem_tb <- read_export("list_membership.csv")
chk("Discovery genes", n_disc, 53, title_int(mem_tb, "Gene budgets", "genes\\. The union"),
    "list_membership.csv title block ('Most lists contain 53 genes')",
    "list_membership.csv 'Shortlist code' = DISCOVERY")
chk("Connected genes in the STRING network", n_conn, 469,
    title_int(se, "Positional candidate network", "connected genes"),
    "string_edges.csv title block", "string_edges.csv distinct gene IDs")
chk("Consensus hubs", n_hubs, 53, title_int(mem_tb, "Gene budgets", "hubs"),
    "list_membership.csv title block", "list_membership.csv 'Shortlist code' = HUBS")
cyr <- cy[`Coronary evidence rule` == "Regional coronary evidence" &
            `Window half-width in kilobases` == "500" & `Shortlist code` == "HUBS"]
get_cy <- function(co, set, col) cyr[`Coronary cohort` == co & `Assessable set` == set, num(get(col))]
chk("PheWeb assessable loci", pw[["assess"]], 266, get_cy("PheWeb 411.4", "Full assessable set", "Assessable loci"),
    "coverage_yield_contrasts_main.csv", "regional_evidence_hub_lists.csv, controls excluded")
chk("PheWeb positive loci", pw[["pos"]], 14, get_cy("PheWeb 411.4", "Full assessable set", "Positive loci"),
    "coverage_yield_contrasts_main.csv", "regional_evidence_hub_lists.csv, controls excluded")
chk("FinnGen assessable loci", fg[["assess"]], 263, get_cy("FinnGen R13", "Full assessable set", "Assessable loci"),
    "coverage_yield_contrasts_main.csv", "regional_evidence_hub_lists.csv, controls excluded")
chk("FinnGen positive loci", fg[["pos"]], 36, get_cy("FinnGen R13", "Full assessable set", "Positive loci"),
    "coverage_yield_contrasts_main.csv", "regional_evidence_hub_lists.csv, controls excluded")
chk("Jointly assessable loci", n_joint, 261, get_cy("PheWeb 411.4", "Shared assessable set", "Assessable loci"),
    "coverage_yield_contrasts_main.csv shared set", "regional_evidence_hub_lists.csv, controls excluded")
add_check("Jointly assessable loci equal 'Assessable in both cohorts' = Yes", n_joint,
          sum(yes(re[["Assessable in both cohorts"]])), "regional_evidence_hub_lists.csv",
          "regional_evidence_hub_lists.csv flag")

# ------------------------------------------------------------ drawing
fmt <- function(x) format(x, big.mark = ",")
boxes <- list(
  glgc = list(title = "GLGC LDL-C discovery",
              lines = c("European GWAS excluding UK Biobank",
                        sprintf("%s merged loci and %s mapped", fmt(n_merged), fmt(n_mapped))),
              pal = "blue"),
  nom  = list(title = "Gene nomination",
              lines = c("Coding overlap or transcript proximity",
                        sprintf("%s candidate genes", fmt(n_cand))), pal = "blue"),
  disc = list(title = "Discovery ranking",
              lines = c("Coding support, P value and distance",
                        sprintf("%s top-ranked genes", fmt(n_disc))), pal = "green"),
  hub  = list(title = "Network hub ranking",
              lines = c(sprintf("STRING network of %s connected genes", fmt(n_conn)),
                        sprintf("%s consensus hubs", fmt(n_hubs))), pal = "green"),
  pw   = list(title = "UK Biobank PheWeb 411.4",
              lines = c("Primary regional comparison",
                        sprintf("%s assessable loci and %s positive", fmt(pw[["assess"]]), fmt(pw[["pos"]]))),
              pal = "cream"),
  fg   = list(title = "FinnGen R13",
              lines = c("Cross-cohort comparison",
                        sprintf("%s assessable loci and %s positive", fmt(fg[["assess"]]), fmt(fg[["pos"]]))),
              pal = "cream"),
  sec  = list(title = "Secondary analyses",
              lines = c(sprintf("Cross-cohort comparison on %s jointly assessable loci", fmt(n_joint)),
                        "Lead direction, colocalisation and curated gene recall",
                        "Alternative, locus-aware and random gene-set comparisons"),
              pal = "lavender"))
bar_text <- "Coronary evidence at each LDL-C locus"

pal <- list(
  blue     = c(fill = "#EAF1FA", border = "#8DA7CB"),
  green    = c(fill = "#E7F2EF", border = "#7FAE9D"),
  cream    = c(fill = "#FBF1E6", border = "#C9A27A"),
  lavender = c(fill = "#EFEEF5", border = "#A497B6"),
  grey     = c(fill = "#F3F4F6", border = "#A8B2BC"))
ink   <- "#1F2A37"   # text
arrow_col <- "#4B5563"

# Layout in a 0-1 coordinate system (x across, y down), from the v15 image.
L <- list(
  glgc = c(0.030, 0.020, 0.470, 0.180), nom = c(0.530, 0.020, 0.970, 0.180),
  disc = c(0.030, 0.240, 0.470, 0.400), hub = c(0.530, 0.240, 0.970, 0.400),
  bar  = c(0.130, 0.450, 0.870, 0.506),
  pw   = c(0.030, 0.555, 0.470, 0.730), fg  = c(0.530, 0.555, 0.970, 0.730),
  sec  = c(0.030, 0.780, 0.970, 0.970))
cx <- function(b) (b[1] + b[3]) / 2
X <- function(x) unit(x, "npc")
Y <- function(y) unit(1 - y, "npc")

title_size <- 11.5; body_size <- 10; bar_size <- 10.5
draw_box <- function(b, spec) {
  p <- pal[[spec$pal]]
  rect <- rectGrob(x = X(b[1]), y = Y(b[2]), width = X(b[3] - b[1]),
                   height = unit(b[4] - b[2], "npc"), just = c("left", "top"),
                   gp = gpar(fill = p[["fill"]], col = p[["border"]], lwd = 1.1))
  n <- length(spec$lines)
  h <- b[4] - b[2]
  # title at ~30% of the box height for 2 body lines; spread lines evenly below
  ys <- b[2] + h * if (n == 2) c(0.27, 0.56, 0.80) else c(0.20, 0.44, 0.64, 0.84)
  txt <- c(list(textGrob(spec$title, x = X(cx(b)), y = Y(ys[1]),
                         gp = gpar(fontsize = title_size, fontface = "bold", col = ink,
                                   fontfamily = base_family))),
           lapply(seq_len(n), function(i)
             textGrob(spec$lines[i], x = X(cx(b)), y = Y(ys[i + 1]),
                      gp = gpar(fontsize = body_size, col = ink, fontfamily = base_family))))
  gTree(children = do.call(gList, c(list(rect), txt)))
}
arr <- arrow(angle = 28, length = unit(1.8, "mm"), type = "open")
seg <- function(x0, y0, x1, y1, arrowhead = FALSE)
  segmentsGrob(X(x0), Y(y0), X(x1), Y(y1),
               gp = gpar(col = arrow_col, lwd = 1.1, lineend = "butt", linejoin = "mitre"),
               arrow = if (arrowhead) arr else NULL)

build <- function() {
  g <- list()
  for (nm in names(boxes)) g[[nm]] <- draw_box(L[[nm]], boxes[[nm]])
  b <- L$bar
  g$bar <- gTree(children = gList(
    rectGrob(x = X(b[1]), y = Y(b[2]), width = X(b[3] - b[1]), height = unit(b[4] - b[2], "npc"),
             just = c("left", "top"), gp = gpar(fill = pal$grey[["fill"]], col = pal$grey[["border"]], lwd = 1.1)),
    textGrob(bar_text, x = X(cx(b)), y = Y((b[2] + b[4]) / 2),
             gp = gpar(fontsize = bar_size, fontface = "bold", col = ink, fontfamily = base_family))))
  mid <- function(a, z) (a + z) / 2
  xl <- cx(L$glgc); xr <- cx(L$nom); xc <- cx(L$bar)
  # GLGC -> gene nomination
  yv <- mid(L$glgc[2], L$glgc[4])
  g$a1 <- seg(L$glgc[3], yv, L$nom[1], yv, TRUE)
  # gene nomination -> discovery and hub ranking
  y1 <- mid(L$nom[4], L$disc[2])
  g$a2 <- seg(xr, L$nom[4], xr, y1)
  g$a3 <- seg(xl, y1, xr, y1)
  g$a4 <- seg(xl, y1, xl, L$disc[2], TRUE)
  g$a5 <- seg(xr, y1, xr, L$hub[2], TRUE)
  # rankings -> bar
  y2 <- mid(L$disc[4], L$bar[2])
  g$b1 <- seg(xl, L$disc[4], xl, y2); g$b2 <- seg(xr, L$hub[4], xr, y2)
  g$b3 <- seg(xl, y2, xr, y2); g$b4 <- seg(xc, y2, xc, L$bar[2], TRUE)
  # bar -> cohorts
  y3 <- mid(L$bar[4], L$pw[2])
  g$c1 <- seg(xc, L$bar[4], xc, y3); g$c2 <- seg(xl, y3, xr, y3)
  g$c3 <- seg(xl, y3, xl, L$pw[2], TRUE); g$c4 <- seg(xr, y3, xr, L$fg[2], TRUE)
  # cohorts -> secondary analyses
  y4 <- mid(L$pw[4], L$sec[2])
  g$d1 <- seg(xl, L$pw[4], xl, y4); g$d2 <- seg(xr, L$fg[4], xr, y4)
  g$d3 <- seg(xl, y4, xr, y4); g$d4 <- seg(xc, y4, xc, L$sec[2], TRUE)
  gTree(children = do.call(gList, c(list(rectGrob(gp = gpar(fill = "white", col = NA))),
                                    unname(g))))
}

save_fig(build, "Figure_1", 170, 117)
check_text("Figure 1", build)

write_checks("Figure 1", extra_lines = c(
  "Box text as drawn:",
  sprintf("  %s / %s", vapply(boxes, `[[`, "", "title"),
          vapply(boxes, function(b) paste(b$lines, collapse = " / "), "")),
  sprintf("  Middle bar: %s", bar_text)))
