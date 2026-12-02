# fig5_publication_centrality.R
# Figure 5. Publication count against network degree (panel A) and publication
# counts by list (panel B).
# Input: publication_counts_centrality.csv (NCBI gene2pubmed counts, degree,
#        connection flag, list membership). Every plotted value, the Spearman
#        rho and its 95% interval included, is read from this export, so the
#        script can be rerun unchanged when the export is refreshed.
# Spearman rho (degree) and 95% interval, in order of preference:
#   1. a title block row of publication_counts_centrality.csv whose key or
#      value mentions Spearman and degree (three numbers: rho, lower, upper);
#   2. table columns of publication_counts_centrality.csv named like
#      'Spearman ... degree' (rho, lower, upper);
#   3. numbers_for_text.tsv cells for centrality_publication_correlation.tsv
#      row 2 (degree), columns spearman_rho, ci_low and ci_high, accepted only
#      when the rho recomputed from the export table equals the stored rho
#      (to 1e-9), so a refreshed export with stale text numbers fails.
#   The rho is always recomputed from the table as a check.
# Panel A: connected genes with an NCBI publication count.
# Panel B: boxes show the median and interquartile range (type 7 quantiles on
#          raw counts), whiskers the full range; points are jittered with
#          seed 43042 (horizontal jitter only, values unchanged).

current_script <- "fig5_publication_centrality.R"
source("fig_common.R")

SEED <- 43042L
pc <- read_export("publication_counts_centrality.csv")
pc[, pubs := num(`PubMed IDs, all`)]
pc[, deg := num(Degree)]
pc[, net := yes(`Connected in the positional candidate network`)]

net <- pc[net == TRUE & !is.na(pubs)]
net[, hub := yes(HUBS)]
stopifnot(all(net$pubs > 0), all(net$deg > 0))   # log scales

# ---------------------------------------------- Spearman rho and interval
rho_deg <- cor(net$pubs, net$deg, method = "spearman")
rho_btw <- cor(net$pubs, num(net$Betweenness), method = "spearman")
rho_hc  <- cor(net$pubs, num(net$`Harmonic closeness`), method = "spearman")
num3 <- function(s) {
  x <- regmatches(s, gregexpr("-?[0-9]*\\.[0-9]+|-?[0-9]+", s))[[1]]
  as.numeric(x)
}
rho_src <- NA_character_; rho_show <- NULL
tr <- title_rows(pc)
hit <- which(grepl("spearman", tolower(paste(tr$k, tr$value))) &
             grepl("degree", tolower(paste(tr$k, tr$value))))
if (length(hit)) {
  s <- tr$value[hit[1]]
  s <- sub("(?i).*degree", "", s, perl = TRUE)     # numbers after 'degree'
  v <- num3(s)
  if (length(v) >= 3) {
    rho_show <- v[1:3]
    rho_src <- sprintf("publication_counts_centrality.csv title block ('%s')", tr$k[hit[1]])
  }
}
if (is.null(rho_show)) {
  cols <- grep("spearman.*degree|degree.*spearman", names(pc), ignore.case = TRUE, value = TRUE)
  if (length(cols) >= 3) {
    rho_show <- sapply(cols[1:3], function(cn) unique(num(pc[[cn]][nzchar(pc[[cn]])]))[1])
    rho_src <- sprintf("publication_counts_centrality.csv columns %s", paste(cols[1:3], collapse = ", "))
  }
}
if (is.null(rho_show)) {
  f <- "centrality_publication_correlation.tsv"
  v <- num(c(ntt_value(f, row = "2", column = "spearman_rho"),
             ntt_value(f, row = "2", column = "ci_low"),
             ntt_value(f, row = "2", column = "ci_high")))
  if (!anyNA(v) && abs(v[1] - rho_deg) < 1e-9) {
    rho_show <- v
    rho_src <- sprintf("numbers_for_text.tsv (%s row 2; rho matches the value recomputed from publication_counts_centrality.csv)", f)
  }
}
add_check("A: Spearman rho and 95% interval found in a source tied to the export",
          !is.null(rho_show), TRUE, "see script header (three sources in order)",
          "export (rho and interval read, not hard-coded)",
          note = if (is.null(rho_show)) "no source found; panel A shows the recomputed rho without an interval" else rho_src)
if (is.null(rho_show)) rho_show <- c(rho_deg, NA, NA)
add_check("A: Spearman rho (degree) shown equals rho recomputed from the export table",
          sprintf("%.6f", rho_show[1]), sprintf("%.6f", rho_deg),
          "publication_counts_centrality.csv 'PubMed IDs, all' and 'Degree'", "recomputed")
add_check("A: Spearman interval contains rho", isTRUE(rho_show[2] <= rho_show[1] & rho_show[1] <= rho_show[3]),
          TRUE, rho_src, "internal consistency")
ntt_f <- "centrality_publication_correlation.tsv"
for (r in list(c("2", "degree", rho_deg), c("3", "betweenness", rho_btw), c("4", "harmonic closeness", rho_hc))) {
  add_check(sprintf("A: Spearman rho, %s (recomputed), equals numbers_for_text.tsv", r[2]),
            sprintf("%.6f", as.numeric(r[3])),
            sprintf("%.6f", num(ntt_value(ntt_f, row = r[1], column = "spearman_rho"))),
            sprintf("publication_counts_centrality.csv 'PubMed IDs, all' and '%s'", r[2]),
            sprintf("numbers_for_text.tsv (%s row %s)", ntt_f, r[1]))
}
add_check("A: connected genes in network", sum(pc$net),
          title_int(read_export("string_edges.csv"), "Positional candidate network", "connected genes"),
          "publication_counts_centrality.csv connection flag", "string_edges.csv title block")
add_check("A: connected genes with a publication count (points)", nrow(net),
          num(ntt_value(ntt_f, row = "2", column = "mapped_genes")),
          "publication_counts_centrality.csv 'PubMed IDs, all' non-blank", "numbers_for_text.tsv (mapped_genes)")
add_check("A: Hubs plotted", sum(net$hub), sum(yes(pc$HUBS)), "publication_counts_centrality.csv 'HUBS'",
          "list size")

# ---------------------------------------------------------- panel B data
lists_b <- c(HUBS = "Hubs", DEGREE = "Degree-only", NOTEXT_HUBS = "NOTEXT_HUBS",
             DISCOVERY = "Discovery")
B <- rbindlist(c(
  lapply(names(lists_b), function(code) pc[yes(get(code)) & !is.na(pubs),
                                           .(group = lists_b[[code]], pubs, symbol = `Gene symbol`)]),
  list(net[, .(group = "All connected genes", pubs, symbol = `Gene symbol`)])))
grp_levels <- c(unname(lists_b), "All connected genes")
B[, group := factor(group, levels = grp_levels)]
half_up <- function(x) floor(x + 0.5)
stats <- B[, .(n = .N, med = median(pubs),
               q1 = quantile(pubs, 0.25, type = 7), q3 = quantile(pubs, 0.75, type = 7),
               mn = min(pubs), mx = max(pubs)), by = group]
stats[, med_lab := format(half_up(med), big.mark = ",")]

# Expected medians and quartiles: numbers_for_text.tsv cells for
# list_publication_summary.tsv (rows as mapped in the Results sentence:
# hubs 16, degree-only 2, NOTEXT 26, discovery 4, all connected 38).
lps <- "list_publication_summary.tsv"
lps_row <- c("Hubs" = "16", "Degree-only" = "2", "NOTEXT_HUBS" = "26",
             "Discovery" = "4", "All connected genes" = "38")
for (code in names(lists_b)) {
  gname <- lists_b[[code]]
  add_check(sprintf("B: %s genes with a count", gname), stats[group == gname, n],
            sum(yes(pc[[code]]) & !is.na(pc$pubs)),
            "publication_counts_centrality.csv membership and 'PubMed IDs, all'",
            "publication_counts_centrality.csv",
            note = sprintf("%d of %d list genes have a count", stats[group == gname, n], sum(yes(pc[[code]]))))
}
for (gname in grp_levels) {
  r <- stats[group == gname]
  add_check(sprintf("B: %s median, Q1, Q3 publications", gname),
            sprintf("%s; %s; %s", format(r$med), format(r$q1), format(r$q3)),
            sprintf("%s; %s; %s", ntt_value(lps, row = lps_row[[gname]], column = "median_pmids"),
                    ntt_value(lps, row = lps_row[[gname]], column = "q1_pmids"),
                    ntt_value(lps, row = lps_row[[gname]], column = "q3_pmids")),
            "publication_counts_centrality.csv 'PubMed IDs, all' (type 7 quantiles)",
            sprintf("numbers_for_text.tsv (%s row %s)", lps, lps_row[[gname]]))
}

# ------------------------------------------------------------- panel A
net[, cat := factor(fifelse(hub, "Hubs", "Other connected genes"),
                    levels = c("Other connected genes", "Hubs"))]
setorder(net, cat)
f3 <- function(x) sprintf("%.3f", x)
rho_lab <- if (is.na(rho_show[2])) sprintf("Spearman ρ = %s", f3(rho_show[1])) else
  sprintf("Spearman ρ = %s\n(95%% CI %s to %s)", f3(rho_show[1]), f3(rho_show[2]), f3(rho_show[3]))
x_max <- max(net$deg); y_max <- max(net$pubs)
y_lim_a <- 10^(log10(y_max) + 0.13)
log_brk <- c(1, 3, 10, 30, 60, 100, 300)
pA <- ggplot(net, aes(x = deg, y = pubs)) +
  geom_point(aes(fill = cat, size = cat), shape = 21, colour = "grey25",
             stroke = 0.2, alpha = 0.9) +
  annotate("text", x = 1, y = 10^(log10(y_max) - 0.09), label = rho_lab,
           hjust = 0, vjust = 1, size = 7 / .pt, family = base_family, lineheight = 0.95) +
  scale_fill_manual(values = c("Other connected genes" = col_neither,
                               "Hubs" = unname(list_cols["Hubs"])),
                    breaks = c("Hubs", "Other connected genes"),
                    labels = c(sprintf("Hubs (n = %d)", sum(net$hub)),
                               sprintf("Other connected genes (n = %d)", sum(!net$hub))),
                    name = NULL) +
  scale_size_manual(values = c("Other connected genes" = 1.1, "Hubs" = 1.7),
                    guide = "none") +
  scale_x_log10(breaks = log_brk[log_brk <= x_max * 1.15], limits = c(0.9, x_max * 1.15)) +
  scale_y_log10(breaks = 10^(0:floor(log10(y_max))),
                labels = label_comma(), limits = c(1, y_lim_a)) +
  annotation_logticks(sides = "lb", linewidth = 0.25,
                      short = unit(0.6, "mm"), mid = unit(1, "mm"),
                      long = unit(1.4, "mm"), colour = "grey40") +
  labs(x = "Network degree (log scale)",
       y = "PubMed publications per gene (log scale)", tag = "A") +
  guides(fill = guide_legend(override.aes = list(size = 2))) +
  theme_fig() +
  theme(legend.position = "inside", legend.position.inside = c(0.99, 0.01),
        legend.justification = c(1, 0), legend.direction = "vertical",
        legend.margin = margin(1, 2, 1, 2),
        legend.background = element_rect(fill = "white", colour = "grey80",
                                         linewidth = 0.25))

# ------------------------------------------------------------- panel B
grp_cols <- c(list_cols[unname(lists_b)], "All connected genes" = "grey45")
set.seed(SEED)
B[, xj := as.integer(group) + runif(.N, -0.22, 0.22)]
stats[, xi := as.integer(group)]
y_top <- 10^(log10(max(B$pubs)) + 0.30)
pB <- ggplot() +
  geom_point(data = B, aes(x = xj, y = pubs, colour = group), size = 0.6,
             alpha = 0.45, stroke = 0) +
  geom_segment(data = stats, aes(x = xi, xend = xi, y = mn, yend = q1, colour = group),
               linewidth = 0.35) +
  geom_segment(data = stats, aes(x = xi, xend = xi, y = q3, yend = mx, colour = group),
               linewidth = 0.35) +
  geom_rect(data = stats, aes(xmin = xi - 0.3, xmax = xi + 0.3, ymin = q1, ymax = q3,
                              colour = group), fill = NA, linewidth = 0.45) +
  geom_segment(data = stats, aes(x = xi - 0.3, xend = xi + 0.3, y = med, yend = med,
                                 colour = group), linewidth = 0.9) +
  geom_text(data = stats, aes(x = xi, y = y_top, label = med_lab), size = 7 / .pt,
            family = base_family, fontface = "bold") +
  annotate("text", x = 0.45, y = y_top, label = "Median", hjust = 1,
           size = 7 / .pt, family = base_family) +
  scale_colour_manual(values = grp_cols, guide = "none") +
  scale_x_continuous(breaks = seq_along(grp_levels),
                     labels = c("Hubs", "Degree-\nonly", "NOTEXT_\nHUBS",
                                "Discovery", "All\nconnected\ngenes"),
                     limits = c(-0.25, 5.5), expand = c(0, 0)) +
  scale_y_log10(breaks = 10^(0:floor(log10(max(B$pubs)))), labels = label_comma(),
                limits = c(1, y_top * 1.36)) +
  annotation_logticks(sides = "l", linewidth = 0.25, short = unit(0.6, "mm"),
                      mid = unit(1, "mm"), long = unit(1.4, "mm"), colour = "grey40") +
  labs(x = NULL, y = "PubMed publications per gene (log scale)", tag = "B") +
  theme_fig() +
  theme(panel.grid.major.x = element_blank())
add_check("All publication counts lie within the plotted y range",
          all(B$pubs >= 1 & B$pubs <= y_top) && all(net$pubs <= y_lim_a),
          TRUE, "panels A and B axis limits", "design (no point dropped)")

build <- function() {
  arrangeGrob(ggplotGrob(pA), ggplotGrob(pB), ncol = 2, widths = c(1, 1.08))
}
save_fig(build, "Figure_5", 174, 85)
check_text("Figure 5", build)

write_checks("Figure 5", extra_lines = c(
  sprintf("Spearman rho shown: %s (95%% interval %s to %s). Source: %s.",
          f3(rho_show[1]), f3(rho_show[2]), f3(rho_show[3]), rho_src),
  sprintf("Recomputed from the export: degree %.6f, betweenness %.6f, harmonic closeness %.6f (n = %d).",
          rho_deg, rho_btw, rho_hc, nrow(net)),
  sprintf("Panel B: %s.", paste(stats[, sprintf("%s n = %d, median %s (IQR %s to %s, range %s to %s)",
                                                 group, n, format(med), format(q1), format(q3),
                                                 format(mn), format(mx))], collapse = "; ")),
  sprintf("Jitter seed %d (panel B, horizontal only).", SEED)))
