# Relate publication counts to network centrality and list membership.
library(data.table)
setDTthreads(1L)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
cli <- commandArgs(trailingOnly = TRUE)
stopifnot(length(cli) == 3L, dir.exists(cli[1L]), file.exists(cli[2L]), dir.exists(cli[3L]))
freeze <- cli[1L]
out <- cli[3L]
args <- c(freeze, "", cli[2L], out)
analysis_class_a24 <- "secondary exploratory"
plan <- parse("02_Methods/08_Final_analysis/score_gene_diagnostics.R")
assignment <- function(e) {
  if (is.call(e) && identical(e[[1L]], as.name("<-")) && is.symbol(e[[2L]])) return(as.character(e[[2L]]))
  ""
}
labels <- vapply(plan, assignment, character(1))
stopifnot(sum(labels=="write_result")==1L)
eval(plan[[which(labels=="write_result")]])
for (e in parse("02_Methods/06_Sensitivity_analyses/score_lead_selection_sensitivity.R")) {
  if (assignment(e) %in% c("interval","draw_blocks")) eval(e)
}
stopifnot(exists("interval"), exists("draw_blocks"))
lists <- fread(file.path(freeze, "lists.tsv"))
members <- lapply(split(lists$gene, lists$shortlist), unique)
stopifnot(length(members)==18L)
start <- which(labels=="publication")
finish <- which(vapply(plan,function(e) {
  is.call(e) && identical(e[[1L]], as.name("write_result")) &&
    length(e)==3L && identical(e[[3L]], "publication_random_reference")
}, logical(1L)))
stopifnot(length(start)==1L, length(finish)==1L, finish>start)
for (e in plan[start:finish]) eval(e)
stopifnot(nrow(network)==469L, all(centrality$gene %chin% publication$gene),
          all(unlist(members) %chin% publication$gene), nrow(pub_summary)==38L,
          all(pub_summary$in_snapshot==pub_summary$genes),
          all(correlations$valid_bootstrap_draws==2000L),
          all(correlations$ci_low<=correlations$spearman_rho & correlations$spearman_rho<=correlations$ci_high),
          length(refs)==2L, all(vapply(refs,nrow,integer(1L))==2L),
          all(vapply(refs,function(x) all(x$valid_draws==10000L),logical(1L))))
cat("PASS 18 shortlists and positional network, both count definitions, three paired chromosome-block statistics and both random references.\n")
