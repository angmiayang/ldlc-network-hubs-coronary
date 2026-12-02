# Plot the comparison on loci assessable in both cohorts, with counts for each cohort.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
out <- args[[1L]]
coverage <- fread(file.path(out, "coverage_by_shortlist.tsv"))[scope == "shared_assessable"]
hub <- c("original_hub", "both_hub", "magma_hub", "spredixcan_hub", "expanded_hub")
labels <- c("Original nominations", "Original + both methods", "Original + MAGMA",
            "Original + S-PrediXcan", "Full expansion")
cohorts <- c("PheWeb 411.4", "FinnGen R13")
y <- 5:1
blue <- "#245B81"
amber <- "#99510B"

draw <- function() {
  layout(rbind(1:3, c(4, 4, 4)), widths = c(1.8, 2.65, 2.65), heights = c(3.4, .63))
  par(mar = c(2.4, .3, 2.9, .3), family = "sans", xaxs = "i", yaxs = "i")
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(.55, 5.55))
  title(main = "LDL-C gene nominations", adj = 0, cex.main = .84, line = 1.25)
  text(.02, y, labels, adj = 0, cex = .77)
  for (label in cohorts) {
    rows <- coverage[cohort == label]
    stopifnot(nrow(rows) == 7L, uniqueN(rows$coronary_positive_loci) == 1L)
    hubs <- rows[match(hub, shortlist)]
    degree <- rows[match(c("original_degree", "expanded_degree"), shortlist)]
    stopifnot(!anyNA(hubs$shortlist), !anyNA(degree$shortlist))
    par(mar = c(2.4, .55, 2.9, .8))
    plot.new()
    plot.window(xlim = c(0, 100), ylim = c(.55, 5.55))
    abline(v = seq(0, 100, 25), col = "#DFE4E9", lwd = .7)
    axis(1, at = seq(0, 100, 25), cex.axis = .76, col = "#8B949C", tck = -.022, mgp = c(1.6, .5, 0))
    mtext(label, side = 3, line = 1.3, font = 2, cex = .9)
    mtext(sprintf("%d coronary-positive loci", rows$coronary_positive_loci[1L]), side = 3, line = .18, cex = .7)
    hub_y <- y + c(.16, 0, 0, 0, .16)
    degree_y <- y[c(1, 5)] - .18
    points(hubs$coverage_percent, hub_y, pch = 16, col = blue, cex = 1.02)
    points(degree$coverage_percent, degree_y, pch = 17, col = amber, cex = 1.01)
    text(hubs$coverage_percent, hub_y, sprintf("%d/%d", hubs$covered_positive, hubs$coronary_positive_loci),
         pos = ifelse(hubs$coverage_percent > 77, 2, 4), cex = .67, col = blue, offset = .55)
    text(degree$coverage_percent, degree_y, sprintf("%d/%d", degree$covered_positive, degree$coronary_positive_loci),
         pos = ifelse(degree$coverage_percent > 77, 2, 4), cex = .67, col = amber, offset = .55)
  }
  par(mar = c(0, 0, 0, 0))
  plot.new()
  text(.57, .8, "Coronary-positive loci represented (%)", cex = .78)
  legend(.57, .22, legend = c("Three centralities", "Degree alone"), pch = c(16, 17),
         col = c(blue, amber), horiz = TRUE, bty = "n", cex = .78, xjust = .5, yjust = .5)
}

png(file.path(out, "nomination_ranking_coverage.png"), width = 7.1, height = 4.03,
    units = "in", res = 360, type = "cairo")
draw()
invisible(dev.off())
pdf(file.path(out, "nomination_ranking_coverage.pdf"), width = 7.1, height = 4.03)
draw()
invisible(dev.off())
