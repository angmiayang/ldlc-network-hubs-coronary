# Run the ranking and random draws on the rounded centrality values.
pipeline <- as.list(parse("02_Methods/08_Final_analysis/rank_network_centrality.R"))
stopifnot(identical(pipeline[[1L]], quote(source("02_Methods/03_Networks_and_hubs/compare_rankings.R"))))
eval(pipeline[[1L]])
raw_network_ranks <- network_ranks
network_ranks <- function(genes, network) {
  result <- raw_network_ranks(genes, network)
  measures <- c("degree", "betweenness", "closeness")
  result$centrality[, (measures) := lapply(.SD, round, digits = 8L), .SDcols = measures]
  top <- lapply(measures, function(measure) {
    x <- result$centrality
    head(x$gene[order(-x[[measure]], x$gene)], 100L)
  })
  result$hubs <- Reduce(intersect, top)
  result
}
for (step in pipeline[-1L]) eval(step)
