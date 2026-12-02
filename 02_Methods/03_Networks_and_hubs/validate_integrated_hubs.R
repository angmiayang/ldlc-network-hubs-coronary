# Independent checks of the integrated hub statistics and their denominators.
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE)
stopifnot(length(a) == 2L)
run <- a[[1L]]
traits <- a[[2L]]
get_table <- function(dir, file) fread(file.path(dir, file), na.strings = c("", "NA"))

native <- get_table(run, "MAGMA/magma.genes.out")
pilot <- get_table(run, "Pilot/magma.genes.out")
stopifnot(nrow(native) == 18918L, !anyDuplicated(native$GENE), setequal(native$CHR, 1:22),
          nrow(pilot) == 1994L, all(pilot$CHR == 1L))
genome_chr1 <- native[CHR == 1L][order(GENE)]
setorder(pilot, GENE)
stopifnot(identical(as.data.frame(genome_chr1), as.data.frame(pilot)))
cat("PASS: MAGMA chromosome 1 native results reproduced exactly with the fixed seed.\n")
if (traits == "--magma-only") quit(save = "no")

magma <- get_table(run, "magma_gene_tests.tsv")
twas <- get_table(run, "spredixcan_gene_tissue.tsv")
prior <- fread("03_Results/Step_outputs/02_LDL_loci_and_candidate_genes/Candidate_genes/run_001/locus_gene_assignments.tsv")
cand <- get_table(run, "integrated_gene_evidence.tsv")
hubs <- get_table(run, "expanded_hub_shortlist.tsv")
enr <- get_table(traits, "reactome_pathway_enrichment.tsv")
bg <- get_table(traits, "reactome_background.tsv")
tpm <- get_table(traits, "gtex_median_tpm.tsv")
comparisons <- get_table(run, "integrated_cohort_comparison.tsv")
locus <- get_table(run, "integrated_coronary_loci.tsv")

check_q <- function(p, q) {
  stopifnot(isTRUE(all.equal(p.adjust(p, method = "BH"), q, tolerance = 1e-11)))
}
check_q(magma$p, magma$q)
check_q(twas[status == "valid", pvalue], twas[status == "valid", qvalue])
stopifnot(all(is.na(twas[status != "valid", qvalue])))
check_q(enr$pvalue, enr$qvalue)
stopifnot(!anyDuplicated(magma$gene), nrow(hubs) == 52L, nrow(tpm) == 312L, setequal(tpm$gene, hubs$gene),
          !anyDuplicated(tpm[, .(gene, tissue)]), all(tpm$status[tpm$tpm %in% 0] == "zero"),
          all(tpm$status[is.na(tpm$tpm)] == "missing"),
          !anyDuplicated(bg$gene), all(enr$background_n == nrow(bg)), all(enr$foreground_n == sum(bg$is_hub)),
          all(enr$background_members >= 5L & enr$background_members <= 200L),
          all(cand[gene %in% prior$gene, original_positional == 1L]))
stopifnot(all(cand[eligible == 1L & original_positional == 0L, (magma_pass == 1L | twas_pass == 1L) & !is.na(gene_start_locus)]))
for (i in seq_len(nrow(enr))) {
  row <- enr[i]
  k <- row$hits
  s <- row$background_members
  n <- row$foreground_n
  background_n <- row$background_n
  p <- phyper(k - 1L, s, background_n - s, n, lower.tail = FALSE)
  stopifnot(abs(row$pvalue - p) < 1e-11)
}
for (i in seq_len(nrow(comparisons))) {
  row <- comparisons[i]
  pos <- if (row$cohort == "PheWeb 411.4") locus$pheweb_assessment else locus$finngen_assessment
  shared <- if (row$scope == "shared_assessable") locus$shared_assessable else rep(TRUE, nrow(locus))
  stopifnot(row$assessable_loci == sum(pos %in% c("coronary_positive", "coronary_no_genomewide_hit") & shared),
            row$coronary_positive_loci == sum(pos == "coronary_positive" & shared),
            row$original_covered == sum(locus$original_hub & pos == "coronary_positive" & shared),
            row$expanded_covered == sum(locus$expanded_hub & pos == "coronary_positive" & shared))
}

fitted <- magma[native, on = c(gene = "GENE")]
stopifnot(nrow(fitted) == nrow(magma), all(fitted$n_snps == fitted$NSNPS), all(fitted$p == fitted$P))
cat("PASS: three BH families, Fisher probabilities, expression grid, eligibility and paired coverage counts confirmed.\n")
