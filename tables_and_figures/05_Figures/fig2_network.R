# fig2_network.R
# Figure 2. STRING v12.0 positional candidate network and the definition of the hub and discovery lists.
# A. All 469 connected genes and 1,776 edges. Kamada-Kawai layout per component (igraph, seed 43042); the
#    four two-gene components sit in one labelled row at the lower right. Edges between two hubs are drawn in
#    the hub colour; all other edges are pale. Genes in neither list are de-emphasised. Labels form one column
#    left of the hub core; each labelled node is ringed and its leader line stops at the ring.
# B. How the two lists are defined: every connected gene placed by its position
#    in the three-centrality order (worst rank across degree, betweenness and
#    harmonic closeness, then the sum of ranks, then gene ID). The 53 hubs are
#    the first 53 genes. Discovery genes are spread along the order, and eight
#    discovery genes had no retained edge.
# Inputs (read-only): string_edges.csv, list_membership.csv,
#   publication_counts_centrality.csv, hub_genes_coronary_evidence.csv.

current_script <- "fig2_network.R"
source("fig_common.R")
suppressPackageStartupMessages(library(igraph))
SEED <- 43042L

# ------------------------------------------------------------ data
se  <- read_export("string_edges.csv")
mem <- load_membership()
pc  <- read_export("publication_counts_centrality.csv")
hg  <- read_export("hub_genes_coronary_evidence.csv")
edges <- se[, .(a = `First Ensembl gene ID`, b = `Second Ensembl gene ID`,
                score = num(`STRING combined score`))]
g <- graph_from_data_frame(edges, directed = FALSE)
deg <- degree(g)
sym <- c(setNames(pc[["Gene symbol"]], pc[["Stable Ensembl gene ID"]]),
         setNames(mem$symbol, mem$gene_id))
sym <- sym[!duplicated(names(sym))]
hub_ids  <- mem[code == "HUBS", gene_id]
disc_ids <- mem[code == "DISCOVERY", gene_id]
cat_levels <- c("Hubs only", "Discovery only", "Hubs and Discovery", "Neither list")
nodes <- data.table(id = V(g)$name, degree = as.integer(deg[V(g)$name]))
nodes[, symbol := unname(sym[id])]
nodes[, `:=`(hub = id %in% hub_ids, disc = id %in% disc_ids)]
nodes[, cat := factor(fifelse(hub & disc, cat_levels[3], fifelse(hub, cat_levels[1],
                      fifelse(disc, cat_levels[2], cat_levels[4]))), levels = cat_levels)]

# ------------------------------------------------- three-centrality order
cn <- pc[yes(`Connected in the positional candidate network`),
         .(id = `Stable Ensembl gene ID`, d = num(Degree), b = num(Betweenness),
           h = num(`Harmonic closeness`))]
rk <- function(v, id) { o <- order(-round(v, 8), id); r <- integer(length(v)); r[o] <- seq_along(v); r }
cn[, `:=`(rd = rk(d, id), rb = rk(b, id), rh = rk(h, id))]
cn[, `:=`(worst = pmax(rd, rb, rh), rsum = rd + rb + rh)]
setorder(cn, worst, rsum, id)
cn[, pos := seq_len(.N)]

# --------------------------------------------------------- checks
add_check("Connected genes (nodes)", vcount(g), 469, "string_edges.csv distinct IDs", "Figure 2 and text")
add_check("Undirected edges", ecount(g), 1776, "string_edges.csv rows", "Figure 2 and text")
dh <- setNames(num(hg[["Network degree"]]), hg[["Stable Ensembl gene ID"]])
add_check("Hub degree from edges equals hub_genes_coronary_evidence.csv", all(dh[hub_ids] == deg[hub_ids]), TRUE,
          "string_edges.csv vs hub_genes_coronary_evidence.csv", "internal consistency")
add_check("Degree from edges equals publication_counts_centrality.csv for all connected genes",
          all(cn[, setNames(d, id)][nodes$id] == nodes$degree), TRUE, "publication_counts_centrality.csv 'Degree'",
          "internal consistency")
add_check("Genes with worst centrality rank <= 100 are exactly the 53 hubs",
          setequal(cn[worst <= 100, id], hub_ids) && cn[worst <= 100, .N] == 53, TRUE,
          "publication_counts_centrality.csv centralities, ranked (8 decimals, ties by gene ID)", "list_membership.csv HUBS")
add_check("First 53 genes in the three-centrality order are the hubs", setequal(cn[pos <= 53, id], hub_ids), TRUE,
          "three-centrality order", "list_membership.csv HUBS")
n_shared <- sum(nodes$hub & nodes$disc)
n_disc_conn <- sum(nodes$disc); n_disc_none <- length(disc_ids) - n_disc_conn
add_check("Shared Hubs and Discovery genes", n_shared, length(intersect(hub_ids, disc_ids)),
          "network nodes", "list_membership.csv")
add_check("Discovery genes without a retained edge", n_disc_none,
          sum(yes(pc$DISCOVERY) & !yes(pc[["Connected in the positional candidate network"]])),
          "53 minus connected discovery genes", "publication_counts_centrality.csv")
n_disc_out <- cn[id %in% disc_ids & pos > 53, .N]
add_check("Discovery genes in, beyond and without the hub positions sum to 53",
          n_shared + n_disc_out + n_disc_none, 53, "panel B", "list size")

# --------------------------------------------------------- layout (as Figure 2)
cc <- components(g)
comp_ids <- split(V(g)$name, cc$membership)
comp_ids <- comp_ids[order(-lengths(comp_ids), sapply(comp_ids, min))]
xy <- list()
for (k in seq_along(comp_ids)) {
  sg <- induced_subgraph(g, comp_ids[[k]])
  set.seed(SEED); l <- layout_with_kk(sg)
  xy[[k]] <- data.table(id = V(sg)$name, x = l[, 1], y = l[, 2], comp = k)
}
xy <- rbindlist(xy)
main <- xy[comp == 1]
sc <- max(diff(range(main$x)), diff(range(main$y)))
main[, `:=`(x = (x - min(x)) / sc, y = (y - min(y)) / sc)]
# All 469 connected genes and 1,776 edges are drawn, as stated in the text. The four components outside the
# largest are gene pairs linked only to each other; they sit in one labelled row at the lower right of the panel.
small <- xy[comp > 1]
add_check("Components outside the largest are two-gene pairs", all(small[, .N, by = comp]$N == 2), TRUE,
          "components of the network", "Figure 2 legend")
n_pairs <- uniqueN(small$comp)
small[, k := as.integer(factor(comp))]
small[, end := seq_len(.N) - 1L, by = comp]
pair_x0 <- max(main$x) - 0.03 - (n_pairs - 1) * 0.075 - 0.045
small[, `:=`(x = pair_x0 + (k - 1) * 0.075 + end * 0.045, y = 0.015)]
nodes_all <- copy(nodes)
nodes <- merge(nodes, rbind(main[, .(id, x, y)], small[, .(id, x, y)]), by = "id")
el <- as_edgelist(g, names = TRUE)
add_check("Genes drawn in panel A equal all connected genes", nrow(nodes), vcount(g), "panel A nodes", "string_edges.csv and text (469)")
add_check("Edges drawn in panel A equal all edges", nrow(el), ecount(g), "panel A edges", "string_edges.csv and text (1,776)")
pos <- nodes[, .(id, x, y, hub)]
seg <- data.table(a = el[, 1], b = el[, 2])
seg <- merge(seg, pos, by.x = "a", by.y = "id"); setnames(seg, c("x", "y", "hub"), c("x1", "y1", "hub1"))
seg <- merge(seg, pos, by.x = "b", by.y = "id"); setnames(seg, c("x", "y", "hub"), c("x2", "y2", "hub2"))
seg[, hubhub := hub1 & hub2]
edge_levels <- c("Association between two hubs", "Other STRING association")
seg[, etype := factor(fifelse(hubhub, edge_levels[1], edge_levels[2]), levels = edge_levels)]
n_hubhub <- seg[hubhub == TRUE, .N]

# ---------------------------------------------------------- labels
# All six labelled genes lie on the left side of the hub core, so their labels form one column just
# left of the core, in the vertical order of their nodes and evenly spaced (leader lines do not cross).
lab_genes <- c("PCSK9", "HMGCR", "APOB", "APOE", "SORT1", "LDLR")
lab <- nodes[symbol %in% lab_genes]
add_check("Labelled LDL-C genes present", nrow(lab), length(lab_genes), "gene symbols", "Figure 2 legend")
hubs_xy <- nodes[hub == TRUE]
lx_col <- min(quantile(hubs_xy$x, 0.03), min(lab$x)) - 0.055
spacing <- 0.058
slots <- mean(lab$y) + spacing * ((nrow(lab) - 1) / 2 - (seq_len(nrow(lab)) - 1))   # top to bottom
crosses <- function(p1, p2, q1, q2) {   # proper intersection of segments p1-p2 and q1-q2
  o <- function(a, b, c) sign((b[1] - a[1]) * (c[2] - a[2]) - (b[2] - a[2]) * (c[1] - a[1]))
  o(p1, p2, q1) * o(p1, p2, q2) < 0 && o(q1, q2, p1) * o(q1, q2, p2) < 0
}
perms <- function(v) if (length(v) <= 1) list(v) else do.call(c, lapply(seq_along(v), function(i) lapply(perms(v[-i]), function(r) c(v[i], r))))
best <- NULL; best_cost <- Inf
for (pm in perms(seq_len(nrow(lab)))) {   # pm[k] = gene placed in slot k
  ends <- lapply(seq_along(pm), function(k) list(a = c(lab$x[pm[k]], lab$y[pm[k]]), b = c(lx_col, slots[k])))
  nx <- 0
  for (i in seq_along(ends)) for (j in seq_along(ends)) if (i < j && crosses(ends[[i]]$a, ends[[i]]$b, ends[[j]]$a, ends[[j]]$b)) nx <- nx + 1
  cost <- nx * 100 + sum(sapply(ends, function(e) sqrt(sum((e$a - e$b)^2))))
  if (cost < best_cost) { best_cost <- cost; best <- pm }
}
lab <- lab[best]
lab[, `:=`(lx = lx_col, ly = slots, hj = 1, vj = 0.5)]
add_check("Label leader lines do not cross", best_cost < 100, TRUE, "label placement", "design")

# ---------------------------------------------------------- panel A
fill_vals <- c("Hubs only" = unname(list_cols["Hubs"]), "Discovery only" = unname(list_cols["Discovery"]),
               "Hubs and Discovery" = col_both, "Neither list" = "#D9D9D9")
fill_n <- table(nodes_all$cat)          # all 469 connected genes, as in the text
add_check("Key counts sum to all connected genes", sum(fill_n), vcount(g), "key counts", "text (469)")
add_check("Key count for Discovery only", as.integer(fill_n["Discovery only"]), n_disc_out, "key counts", "panel B (discovery genes beyond position 53)")
fill_labs <- setNames(sprintf("%s (n = %d)", cat_levels, as.integer(fill_n[cat_levels])), cat_levels)
draw_order <- c("Neither list", "Discovery only", "Hubs only", "Hubs and Discovery")
nodes[, ord := match(as.character(cat), draw_order)]
setorder(nodes, ord, degree)
bg <- nodes[cat == "Neither list"]; fg <- nodes[cat != "Neither list"]
# Marker ring around each labelled node: the node's own drawn size (scale_size_area, max_size 3.8) plus a margin
MAXSIZE <- 3.8
lab[, ring := MAXSIZE * sqrt(degree / max(nodes$degree)) + 1.1]

lead <- lab[, .(x0 = lx, y0 = ly, x1 = x, y1 = y)]   # leader lines; first pass runs to the node centre
make_pA <- function(lead) ggplot() +
  geom_segment(data = seg[hubhub == FALSE], aes(x = x1, y = y1, xend = x2, yend = y2, colour = etype),
               linewidth = 0.1, alpha = 0.4) +
  geom_segment(data = seg[hubhub == TRUE], aes(x = x1, y = y1, xend = x2, yend = y2, colour = etype),
               linewidth = 0.2, alpha = 0.5) +
  geom_point(data = bg, aes(x = x, y = y, size = degree, fill = cat), shape = 21,
             colour = "white", stroke = 0.15) +
  geom_point(data = fg, aes(x = x, y = y, size = degree, fill = cat), shape = 21,
             colour = "grey20", stroke = 0.2) +
  annotate("text", x = max(small$x), y = 0.015 + 0.03, label = "Gene pairs linked only to each other",
           hjust = 1, vjust = 0, size = 6.3 / .pt, family = base_family, colour = "grey30") +
  geom_segment(data = lead, aes(x = x0, y = y0, xend = x1, yend = y1), colour = "grey25", linewidth = 0.3) +
  geom_point(data = lab, aes(x = x, y = y), shape = 21, size = lab$ring, stroke = 0.5, colour = "black", fill = NA) +
  geom_label(data = lab, aes(x = lx, y = ly, label = symbol, hjust = hj, vjust = vj),
             family = base_family, fontface = "italic", size = 7.5 / .pt, fill = alpha("white", 0.92),
             linewidth = 0, label.padding = unit(0.6, "mm"), label.r = unit(0.4, "mm")) +
  scale_fill_manual(values = fill_vals, breaks = cat_levels, labels = fill_labs,
                    name = sprintf("Connected genes (n = %d)", vcount(g)), drop = FALSE) +
  scale_size_area(max_size = MAXSIZE, breaks = c(1, 10, 50), name = "Degree (number of associations)") +
  scale_colour_manual(values = setNames(c(unname(list_cols["Hubs"]), "grey72"), edge_levels), breaks = edge_levels, name = NULL) +
  guides(fill = guide_legend(order = 1, override.aes = list(size = 2.6, colour = c("grey20", "grey20", "grey20", "grey60"))),
         size = guide_legend(order = 2, direction = "horizontal", title.position = "top",
                             override.aes = list(fill = "grey70")),
         colour = guide_legend(order = 3, override.aes = list(linewidth = 0.6, alpha = 1))) +
  coord_equal(clip = "off") +
  theme_fig() +
  theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(),
        panel.grid = element_blank(), panel.border = element_blank(),
        legend.position = "right", legend.justification = c(0, 0.5), legend.box = "vertical",
        legend.box.just = "left", legend.spacing.y = unit(4, "mm"), legend.key.spacing.y = unit(0.6, "mm"),
        legend.title = element_text(size = 7), legend.background = element_blank(),
        legend.box.margin = margin(0, 0, 0, 6))

# Leader lines are drawn over the nodes and stop at the outside of each ring. The ring radius is converted
# from mm to data units using the drawn panel size (coord_equal: the panel is limited by width or height).
W_MM <- 174; H_MM <- 152; hA <- 112; hB <- 38
pA <- make_pA(lead)
mm_per_unit <- local({
  pdf(NULL, width = W_MM / 25.4, height = H_MM * hA / (hA + hB) / 25.4); on.exit(dev.off())
  gt <- ggplotGrob(pA)
  fixed_w <- convertWidth(sum(gt$widths[unitType(gt$widths) != "null"]), "mm", valueOnly = TRUE)
  fixed_h <- convertHeight(sum(gt$heights[unitType(gt$heights) != "null"]), "mm", valueOnly = TRUE)
  pp <- ggplot_build(pA)$layout$panel_params[[1]]
  xr <- diff(pp$x.range); yr <- diff(pp$y.range)
  min((W_MM - fixed_w) / xr, (H_MM * hA / (hA + hB) - fixed_h) / yr)
})
r_unit <- (0.375 * lab$ring + 0.15) / mm_per_unit          # ring radius (pch 21 diameter = 0.75 x size mm) in data units
d <- sqrt((lab$lx - lab$x)^2 + (lab$ly - lab$y)^2)
lead <- lab[, .(x0 = lx, y0 = ly, x1 = x + (lx - x) * r_unit / d, y1 = y + (ly - y) * r_unit / d)]
pA <- make_pA(lead)
add_check("Leader lines end outside the node centre (at the ring)", all(r_unit > 0 & r_unit < d), TRUE, "label geometry", "design")

# ---------------------------------------------------------- panel B
x_none <- nrow(cn) + 34
tk <- rbind(
  cn[id %in% hub_ids, .(row = "Hubs", x = pos, fill = fifelse(id %in% disc_ids, col_both, unname(list_cols["Hubs"])))],
  cn[id %in% disc_ids, .(row = "Discovery", x = pos, fill = fifelse(id %in% hub_ids, col_both, unname(list_cols["Discovery"])))],
  data.table(row = "Discovery", x = x_none + seq(-7, 7, length.out = n_disc_none), fill = unname(list_cols["Discovery"])))
tk[, y := fifelse(row == "Hubs", 2, 1)]
ann <- data.table(
  x = c(27, (54 + nrow(cn)) / 2, x_none),
  y = 0.45,
  label = c(sprintf("%d shared genes", n_shared), sprintf("%d discovery genes outside the hub positions", n_disc_out),
            sprintf("%d without\nan edge", n_disc_none)))
pB <- ggplot() +
  annotate("rect", xmin = 0.5, xmax = 53.5, ymin = 0.35, ymax = 2.55, fill = unname(list_cols["Hubs"]), alpha = 0.10) +
  annotate("text", x = 0.5, y = 2.62, hjust = 0, vjust = 0, size = 6.5 / .pt, family = base_family,
           label = "Hub rule: top 100 on degree, betweenness and harmonic closeness (first 53 genes)") +
  annotate("segment", x = 1, xend = nrow(cn), y = c(1, 2), yend = c(1, 2), colour = "grey85", linewidth = 0.25) +
  geom_segment(data = tk[fill == col_both & row == "Hubs"], aes(x = x, xend = x, y = 1.3, yend = 1.7),
               colour = "grey35", linewidth = 0.3, linetype = "11") +
  geom_segment(data = tk[fill == col_both], aes(x = x, xend = x, y = y - 0.3, yend = y + 0.3),
               colour = "grey25", linewidth = 0.75) +
  geom_segment(data = tk, aes(x = x, xend = x, y = y - 0.28, yend = y + 0.28, colour = fill), linewidth = 0.45) +
  geom_text(data = ann, aes(x = x, y = y, label = label), size = 6.3 / .pt, family = base_family,
            colour = "grey25", vjust = 1, lineheight = 0.9) +
  scale_colour_identity() +
  scale_y_continuous(breaks = c(1, 2), labels = c("Discovery\n(53 genes)", "Hubs\n(53 genes)"),
                     limits = c(-0.3, 2.95), expand = c(0, 0)) +
  scale_x_continuous(breaks = c(1, 53, 100, 200, 300, 400, nrow(cn), x_none),
                     labels = c("1", "53", "100", "200", "300", "400", as.character(nrow(cn)), "No edge"),
                     limits = c(-2, x_none + 22), expand = c(0, 0)) +
  labs(x = "Position in the centrality order (worst rank across degree, betweenness and harmonic closeness)", y = NULL) +
  theme_fig() +
  theme(panel.grid = element_blank(), panel.border = element_blank(), axis.ticks.y = element_blank(),
        axis.line.x = element_line(colour = "grey40", linewidth = 0.3), axis.text.y = element_text(lineheight = 0.9))

# Panel tags drawn at the same left position for both panels
tag <- function(lbl, y) textGrob(lbl, x = unit(1.2, "mm"), y = y, just = c("left", "top"),
                                 gp = gpar(fontfamily = base_family, fontface = "bold", fontsize = 9))
build <- function() gTree(children = gList(
  arrangeGrob(ggplotGrob(pA), ggplotGrob(pB), ncol = 1, heights = c(hA, hB)),
  tag("A", unit(1, "npc") - unit(1.2, "mm")),
  tag("B", unit(hB / (hA + hB), "npc") - unit(0.5, "mm"))))
save_fig(build, "Figure_2", W_MM, H_MM)
check_text("Figure 2", build)
write_checks("Figure 2", extra_lines = c(
  sprintf("Layout: igraph layout_with_kk per component, set.seed(%d). Hub-hub edges drawn in hub colour: %d.", SEED, n_hubhub),
  sprintf("Panel A: all %d genes and %d edges drawn; %d two-gene pairs in one row at the lower right. Key counts: %s.",
          nrow(nodes), nrow(el), n_pairs, paste(fill_labs, collapse = "; ")),
  sprintf("Panel B: %d shared, %d discovery genes beyond position 53, %d discovery genes without an edge.",
          n_shared, n_disc_out, n_disc_none)))
