# Network hubs at LDL cholesterol loci and coronary atherosclerosis evidence

[![Code: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)
[![Data: CC BY 4.0](https://img.shields.io/badge/data-CC%20BY%204.0-lightgrey.svg)](LICENSE-DATA.md)
![Python 3.13](https://img.shields.io/badge/Python-3.13-3776AB.svg)
![R 4.5](https://img.shields.io/badge/R-4.5-276DC3.svg)
![Conda osx-arm64](https://img.shields.io/badge/conda-osx--arm64-44A833.svg)
![Genome build GRCh38](https://img.shields.io/badge/genome-GRCh38-lightgrey.svg)

Reproducibility package for the article
**"Post-GWAS Gene Prioritisation at LDL Cholesterol Loci: A Locus-Level Evaluation of Network Hubs against Coronary Atherosclerosis Evidence"**
(Mia Yang Ang, Sunway University).

The study defines LDL cholesterol (LDL-C) discovery loci from the GLGC 2021 European meta-analysis without UK Biobank, nominates positional candidate genes in GRCh38 windows around each lead variant (273 mapped windows and 575 positional candidates), and builds a STRING v12.0 network of these candidates. Hub genes taken from network centrality are then compared with other gene lists (top loci, locus-to-gene, STRING variants, locus-aware hubs and a gene-level benchmark) against held-out coronary atherosclerosis evidence in UK Biobank (PheWeb UKB-TOPMed, phenotype 411.4) and FinnGen R13 (I9_CORATHER), at the level of loci rather than genes. The package holds the analysis code, the software environments, the final result tables, key outputs of the final analysis and the list of public input files with checksums. All public data sources were accessed in November 2026; the data themselves are not redistributed.

## Workflow

```
GLGC 2021 LDL-C (GRCh37) ─► 02 LDL loci and candidate genes ─► lead variants, GRCh38 windows,
                              (liftOver, GENCODE v49)            positional candidates
                                         │
                                         ▼
STRING v12.0 ────────────► 03 Networks and hubs ──────────────► network, centrality ranks, hubs;
MAGMA, S-PrediXcan, GTEx,                                       expanded hubs, expression,
Reactome, RegulomeDB                                            pathways, regulatory annotation
                                         │
UKB-TOPMed 411.4, ───────► 04 Coronary evidence ──────────────► regional evidence, lead direction,
FinnGen R13 I9_CORATHER                                         colocalisation in both cohorts
                                         │
Open Targets 26.09 ──────► 05 Comparator lists ───────────────► comparator lists and their scoring
                                         │
                           06 Sensitivity analyses ───────────► list size, nomination, ranking,
                                         │                      lead selection
ChEMBL, mouse phenotypes, ►07 Gene-level evidence ────────────► evidence at loci assessable in
liver eQTL                               │                      both cohorts
                                         ▼
                           08 Final analysis (all lists, ─────► 03_Results/ (result tables)
                              common inputs)                              │
                                                                          ▼
                           04_Tables_and_Figures/ ────────────► Additional file 1 (S1–S10),
                                                                Figures 1–6

01 Genetic correlation (LDSC, LDL-C with coronary atherosclerosis) runs alongside.
```

## Contents

| Folder or file | Purpose | Input | Output |
|---|---|---|---|
| [`01_Data/`](01_Data/) | Index of every public input file read by the analysis | Provider download URLs | [`public_input_files.tsv`](01_Data/public_input_files.tsv) (518 files, about 13.4 GB: path, size, SHA-256, URL) and the two download indexes read by the scripts, [`input_sources.tsv`](01_Data/input_sources.tsv) and [`Integrated_Hubs/input_sources.tsv`](01_Data/Integrated_Hubs/input_sources.tsv) |
| [`02_Methods/`](02_Methods/) | Analysis code in eight numbered folders that follow the Methods (102 scripts), with the Conda environments and run records | Public inputs placed under `01_Data/` | Step outputs under `03_Results/Step_outputs/` (not included) |
| [`02_Methods/run_order.tsv`](02_Methods/run_order.tsv) | Recorded commands in 32 numbered steps, with the output folder of each | – | – |
| [`02_Methods/run_in_env.sh`](02_Methods/run_in_env.sh) | Runs a command in the `ejmhg-ldl` environment with one thread | A command | – |
| [`03_Results/01_Gene_lists_and_network/`](03_Results/01_Gene_lists_and_network/) | Final analysis: gene lists, network edges, centrality ranks, locus windows, gene assignments and random draws | Final analysis run | TSV tables |
| [`03_Results/02_Coronary_evidence/`](03_Results/02_Coronary_evidence/) | Final analysis: regional coronary evidence, locus outcomes, colocalisation fits, coverage by list, paired contrasts and curated gene results | Final analysis run | TSV tables |
| [`03_Results/03_Result_tables/`](03_Results/03_Result_tables/) | Final result tables, the source of Additional file 1 and Figures 1 to 6. [`numbers_for_text.tsv`](03_Results/03_Result_tables/numbers_for_text.tsv) traces each number in the text to its source table, row and column | Final analysis run | CSV and TSV tables |
| [`04_Tables_and_Figures/`](04_Tables_and_Figures/) | Rebuilds Additional file 1 and Figures 1 to 6 from the result tables, and checks every value | `03_Results/03_Result_tables/` | `Output/Additional file 1.xlsx`, `02_Figures/Figure_1.png` … `Figure_6.pdf`, `02_Figures/figure_data_checks.log` |
| [`FILE_MANIFEST.tsv`](FILE_MANIFEST.tsv), [`SHA256SUMS`](SHA256SUMS) | Size and SHA-256 of every file in the package | – | – |

Each script starts with a one-line description of what it does.

| Methods folder | Analysis | Main public inputs | Step output folder (under `03_Results/Step_outputs/`) |
|---|---|---|---|
| [`00_Environment/`](02_Methods/00_Environment/) | Conda environment files and recipes for the locally built LDSC, MAGMA and S-PrediXcan packages | – | – |
| [`01_Genetic_correlation/`](02_Methods/01_Genetic_correlation/) | LDSC genetic correlation between LDL-C and coronary atherosclerosis | LDL-C and UKB-TOPMed summary statistics, LDSC European LD scores | `01_Genetic_correlation/` |
| [`02_LDL_loci_and_candidate_genes/`](02_Methods/02_LDL_loci_and_candidate_genes/) | Public data staging, LDL-C discovery loci, locus windows and candidate genes | GLGC 2021 LDL-C, UCSC hg19-to-hg38 chain, GENCODE v49 | `02_LDL_loci_and_candidate_genes/` |
| [`03_Networks_and_hubs/`](02_Methods/03_Networks_and_hubs/) | STRING network, centrality and hub genes; expanded hubs with MAGMA and S-PrediXcan; expression, pathways and RegulomeDB annotation | STRING v12.0, MAGMA 1000 Genomes EUR reference, GTEx v8 MASHR models, GTEx v8 median TPM, Reactome | `03_Networks_and_hubs/Integrated_hubs/` |
| [`04_Coronary_evidence/`](02_Methods/04_Coronary_evidence/) | Regional coronary evidence, lead-variant direction and colocalisation in UK Biobank and FinnGen | UKB-TOPMed 411.4, FinnGen R13 I9_CORATHER, PolyFun UK Biobank LD matrices | `04_Coronary_evidence/` |
| [`05_Comparator_lists/`](02_Methods/05_Comparator_lists/) | Comparator gene lists (top loci, L2G, STRING variants, locus-aware hubs, gene-level benchmark) and their scoring | Open Targets 26.09, STRING v12.0 full links | `05_Comparator_lists/` |
| [`06_Sensitivity_analyses/`](02_Methods/06_Sensitivity_analyses/) | List size, nomination and ranking, and lead selection | Outputs of earlier steps | `06_Sensitivity_analyses/` |
| [`07_Gene_level_evidence/`](02_Methods/07_Gene_level_evidence/) | Gene-level evidence at the loci assessable in both cohorts (Open Targets, mouse phenotypes, ChEMBL, liver eQTL) | Open Targets 26.09, ChEMBL 37, eQTL Catalogue GTEx liver | `07_Gene_level_evidence/Evidence_table/` |
| [`08_Final_analysis/`](02_Methods/08_Final_analysis/) | Final analysis with all lists on common inputs: gene lists and network, coronary scoring, result tables and publication counts | All of the above, NCBI Gene | `08_Final_analysis/run_001` to `run_005` |

## Where to find a result

| Additional file 1 | Source result table(s) | Also drawn in |
|---|---|---|
| S1 | [`leads_and_windows.csv`](03_Results/03_Result_tables/leads_and_windows.csv) joined with [`regional_evidence_hub_lists.csv`](03_Results/03_Result_tables/regional_evidence_hub_lists.csv) | Figures 1, 3, 4 |
| S2 | [`string_edges.csv`](03_Results/03_Result_tables/string_edges.csv) | Figures 1, 2, 5 |
| S3 | [`list_membership.csv`](03_Results/03_Result_tables/list_membership.csv) with the extra columns of [`locus_aware_list_membership.csv`](03_Results/03_Result_tables/locus_aware_list_membership.csv) | Figures 1, 2 |
| S4 | [`hub_genes_coronary_evidence.csv`](03_Results/03_Result_tables/hub_genes_coronary_evidence.csv) | Figure 2 |
| S5 | [`coverage_yield_contrasts_main.csv`](03_Results/03_Result_tables/coverage_yield_contrasts_main.csv), with [`primary_mcnemar.csv`](03_Results/03_Result_tables/primary_mcnemar.csv) and [`random_reference_summary.csv`](03_Results/03_Result_tables/random_reference_summary.csv) restated in the title block | Figures 1, 3, 4 |
| S6 | [`random_reference_summary.csv`](03_Results/03_Result_tables/random_reference_summary.csv) | – |
| S7 | [`curated_recall.csv`](03_Results/03_Result_tables/curated_recall.csv) | – |
| S8 | [`comparator_coverage_contrasts.csv`](03_Results/03_Result_tables/comparator_coverage_contrasts.csv) and [`locus_aware_coverage_contrasts.csv`](03_Results/03_Result_tables/locus_aware_coverage_contrasts.csv), as one long table | Figures 3, 4 |
| S9 | [`publication_counts_centrality.csv`](03_Results/03_Result_tables/publication_counts_centrality.csv) | Figures 2, 5 |
| S10 | [`evidence_loci_coloc_both_cohorts.csv`](03_Results/03_Result_tables/evidence_loci_coloc_both_cohorts.csv) | Figure 6 |

Each CSV result table starts with a title block (scope, data sources, abbreviations and design notes) above the column names.

## Quick start

**Rebuild the supplementary tables and figures** from the result tables. Requirements, taken from the scripts: Python 3 (standard library only) and R 4.5 with `data.table`, `ggplot2`, `igraph`, `gridExtra` and `scales`, plus the Arial font available to fontconfig. The figures were last drawn with R 4.5.3 on macOS; see [`sessionInfo.txt`](04_Tables_and_Figures/02_Figures/sessionInfo.txt).

```bash
# from the package folder; uses Rscript on PATH unless RSCRIPT is set
RSCRIPT=/path/to/Rscript bash 04_Tables_and_Figures/build_tables_and_figures.sh
```

This writes `04_Tables_and_Figures/Output/Additional file 1.xlsx` and `04_Tables_and_Figures/02_Figures/Figure_1.png` to `Figure_6.pdf`. The table builder reads the workbook back and compares every cell with the result tables. The figure scripts write `02_Figures/figure_data_checks.log`, which compares every plotted value with the result tables; the run ends with a check summary and stops with an error if any check fails.

**Check file integrity:**

```bash
shasum -a 256 -c SHA256SUMS
```

## Full analysis

1. **Environments.** Build the locally packaged tools with `conda build` from the recipes in [`LDSC_Conda/`](02_Methods/00_Environment/LDSC_Conda/) and [`Integrated_Hub_Conda/`](02_Methods/00_Environment/Integrated_Hub_Conda/) (MAGMA and S-PrediXcan). Then create the environments from the explicit lock files:

   ```bash
   conda create --name ejmhg-ldl  --file 02_Methods/00_Environment/environment.osx-arm64.lock       # main
   conda create --name ejmhg-ldsc --file 02_Methods/00_Environment/environment.ldsc.osx-arm64.lock  # LDSC
   conda create --name <hubs-env> --file 02_Methods/00_Environment/environment.hubs.osx-arm64.lock  # MAGMA, S-PrediXcan
   ```

   The analysis ran on macOS (arm64) with Python 3.13.18 and R 4.5.3 in the main environment, and Python 3.11.18 in the LDSC and hubs environments.
2. **Data.** Download the files in [`01_Data/public_input_files.tsv`](01_Data/public_input_files.tsv) from the providers to the listed paths and check each SHA-256. The GWAS summary statistics and other public inputs are not redistributed here; their use is governed by the providers' terms.
3. **Run.** Run the commands in [`02_Methods/run_order.tsv`](02_Methods/run_order.tsv) from the package folder, in step order. Each step writes to the output folder given in the table, under `03_Results/Step_outputs/`. Shell variables such as `$network` stand for that folder. `run_in_env.sh` runs a command inside the `ejmhg-ldl` environment with one thread.
4. **Final analysis.** `08_Final_analysis` writes gene lists and network to `run_001` and `run_002`, coronary scoring to `run_003`, result tables to `run_004` and publication counts to `run_005`. The key files of `run_002` and `run_003` are in `03_Results/01_Gene_lists_and_network/` and `03_Results/02_Coronary_evidence/`, and the tables of `run_004` and `run_005` are in `03_Results/03_Result_tables/`.

Random seeds: 43042 (bootstrap, uniform random reference, MAGMA and the Figure 2 layout) and 43043 (exact-matched random reference). Betweenness is counted over ordered gene pairs, twice the undirected value from igraph.

## Notes and limitations

- **Renaming after the runs.** Script, folder and output-folder names were changed for clarity after the runs, and comments, log messages and provenance labels in some scripts were reworded. No computation was changed, so the scripts differ from the checksums recorded at run time. Steps that check the checksums of earlier steps compare them with the run records written when those steps are re-run.
- **Files outside the package.** Several scripts record the checksum of the analysis plan, `02_Methods/Analysis_Plan.md`, which is not part of this package; place a file at that path before running them. `08_Final_analysis/export_result_tables.py` also reads the column titles of the supplementary tables from the folder named by the `MANUSCRIPT_TABLE_TEMPLATES` environment variable. These templates are part of the manuscript build; the final tables are included.
- **Earlier steps.** Steps before the final analysis are represented by their code and recorded commands; their outputs are not included. A few steps in `run_order.tsv` have no recorded command and point to the scripts named in the step instead. Some scripts of earlier steps also name `analyse_loci.R`, `check_a23_tied_centrality.R`, `coverage_pilot.R` and `rank_locus_benchmark.R`. These are not included because, according to the run records, the outputs of the runs that used them do not feed the final analysis.
- **Stage labels.** In the final analysis, the stage labels in the scripts mean: T1, gene lists and network; T1a, tie handling in the centrality ranks; T2, coronary scoring; T3, result tables; T3b, publication counts.
- **MAGMA and S-PrediXcan steps** call `magma` and `spredixcan` directly, so run them with the hubs environment active.
- **Platform.** The lock files are for macOS arm64. On other platforms, start from [`environment.yml`](02_Methods/00_Environment/environment.yml) and expect package versions to differ.
- **Rebuilding the figures** rewrites `02_Figures/sessionInfo.txt` with the session that ran them.
- **Genome builds.** The LDL-C summary statistics, the MAGMA reference and the PolyFun LD matrices are on GRCh37; the locus windows, the annotation and the coronary summary statistics are on GRCh38. The scripts convert between them with the UCSC chain files listed in `01_Data/`.
- **Scope.** Packaging checks cover file integrity and the agreement of the tables and figures with the result tables, not independent replication of the upstream analysis.

## Citation

If you use this package, please cite the accompanying article (manuscript in preparation; the citation will be added on publication). Citation metadata for the package are in [`CITATION.cff`](CITATION.cff).

## Contact

Dr Mia Yang Ang, Sunway University, Malaysia. Please use [GitHub Issues](../../issues) for questions about the data or code.

## Licence

- Code (all scripts, environment files and build files) is released under the [MIT License](LICENSE).
- Result tables, analysis outputs and the input and run lists (`03_Results/`, `01_Data/public_input_files.tsv`, `02_Methods/run_order.tsv`) are released under [CC BY 4.0](LICENSE-DATA.md).
- The public input data listed in `01_Data/public_input_files.tsv` are not redistributed and remain under their providers' terms.
