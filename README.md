# Reproducibility package: network hubs at LDL cholesterol loci and coronary atherosclerosis

This package accompanies the article "Post-GWAS Gene Prioritisation at LDL Cholesterol Loci: A Locus-Level
Evaluation of Network Hubs against Coronary Atherosclerosis Evidence" (Mia Yang Ang, Sunway University).
It holds the analysis code, the software environments, the final result tables, key outputs of the final analysis
and the list of public input files, with checksums. All public data sources were accessed in November 2026.

## Folders

The folders are numbered in the order of the work: data, methods, results, then the tables and figures of the article.

| Folder or file | What it holds |
|---|---|
| `01_Data/` | `public_input_files.tsv`: every public input file read by the analysis, with the path to place it at, its size, SHA-256 and download URL. Also the two download indexes that the scripts read. The data themselves are not redistributed |
| `02_Methods/` | The 103 analysis scripts in numbered folders that follow the Methods (see below), the Conda environment files, `run_in_env.sh` and `run_order.tsv` |
| `03_Results/01_Gene_lists_and_network/` | Final analysis: gene lists, network edges, centrality ranks, locus windows, gene assignments and random draws |
| `03_Results/02_Coronary_evidence/` | Final analysis: regional coronary evidence, locus outcomes, colocalisation fits, coverage by list, paired contrasts and curated gene results |
| `03_Results/03_Result_tables/` | Final result tables, the source of Additional file 1 and Figures 1 to 6 |
| `04_Tables_and_Figures/` | Code that rebuilds Additional file 1 (`01_Supplementary_tables/`) and Figures 1 to 6 (`02_Figures/`) from the result tables |
| `FILE_MANIFEST.tsv`, `SHA256SUMS` | Size and SHA-256 of every file in this package |

Each script starts with a one-line description of what it does.

| Methods folder | Analysis |
|---|---|
| `02_Methods/00_Environment/` | Conda environment files and recipes for the locally built LDSC, MAGMA and S-PrediXcan packages |
| `02_Methods/01_Genetic_correlation/` | LDSC genetic correlation between LDL-C and coronary atherosclerosis |
| `02_Methods/02_LDL_loci_and_candidate_genes/` | Public data staging, LDL-C discovery loci, locus windows and candidate genes |
| `02_Methods/03_Networks_and_hubs/` | STRING network, centrality and hub genes; expanded hubs with MAGMA and S-PrediXcan; expression, pathways and RegulomeDB annotation |
| `02_Methods/04_Coronary_evidence/` | Regional coronary evidence, lead-variant direction and colocalisation in UK Biobank and FinnGen |
| `02_Methods/05_Comparator_lists/` | Comparator gene lists (top loci, L2G, STRING variants, locus-aware hubs, gene-level benchmark) and their scoring |
| `02_Methods/06_Sensitivity_analyses/` | List size, nomination and ranking, and lead selection |
| `02_Methods/07_Gene_level_evidence/` | Gene-level evidence at the loci assessable in both cohorts (Open Targets, mouse phenotypes, ChEMBL, liver eQTL) |
| `02_Methods/08_Final_analysis/` | Final analysis with all lists on common inputs: gene lists and network, coronary scoring, result tables and publication counts |

## Quick check: rebuild the supplementary tables and figures

```bash
cd 04_Tables_and_Figures
RSCRIPT=/path/to/Rscript bash build_tables_and_figures.sh
```

This writes `Output/Additional file 1.xlsx` and `02_Figures/Figure_1.png` to `Figure_6.pdf`. The table builder reads
the workbook back and compares every cell with the result tables. The figure scripts write
`02_Figures/figure_data_checks.log`, which compares every plotted value with the result tables.

## Full analysis

1. Create the Conda environments from `02_Methods/00_Environment/environment.osx-arm64.lock` (main environment,
   `ejmhg-ldl`), `environment.hubs.osx-arm64.lock` (MAGMA and S-PrediXcan) and `environment.ldsc.osx-arm64.lock`
   (LDSC). The recipes for the locally built LDSC, MAGMA and S-PrediXcan packages are in `LDSC_Conda/` and
   `Integrated_Hub_Conda/`; build them with `conda build` before creating the environments. The analysis ran on
   macOS (arm64) with Python 3.13.18 and R 4.5.3.
2. Download the files in `01_Data/public_input_files.tsv` from the providers to the listed paths and check each
   SHA-256. The GWAS summary statistics and other public inputs are not redistributed here; their use is governed
   by the providers' terms.
3. Run the commands in `02_Methods/run_order.tsv` from the package folder, in step order. Each step writes to the
   output folder given in the table, under `03_Results/Step_outputs/`. Shell variables such as `$network` stand for
   that folder. `run_in_env.sh` runs a command inside the `ejmhg-ldl` environment with one thread.
4. The final analysis (`08_Final_analysis`) writes gene lists and network to `run_001` and `run_002`, coronary
   scoring to `run_003`, result tables to `run_004` and publication counts to `run_005`. The key files of `run_002`
   and `run_003` are in `03_Results/01_Gene_lists_and_network/` and `03_Results/02_Coronary_evidence/`, and the
   tables of `run_004` and `run_005` are in `03_Results/03_Result_tables/`.

Random seeds: 43042 (bootstrap and uniform random reference) and 43043 (exact-matched random reference).
Betweenness is counted over ordered gene pairs, twice the undirected value from igraph.

## Licence

- Code (all scripts, environment files and build files) is released under the MIT Licence; see `LICENSE`.
- Result tables, analysis outputs and the input and run lists (`03_Results/`, `01_Data/public_input_files.tsv`,
  `02_Methods/run_order.tsv`) are released under the Creative Commons Attribution 4.0 International licence
  (CC BY 4.0); see `LICENSE-DATA.md`.
- The public input data listed in `01_Data/public_input_files.tsv` are not redistributed and remain under their
  providers' terms.

## Citation

Please cite the accompanying article. Citation metadata for this package are in `CITATION.cff`.

## Notes

- Script, folder and output-folder names were changed for clarity after the runs, and comments, log messages and
  provenance labels in some scripts were reworded. No computation was changed, so the scripts differ from the
  checksums recorded at run time. Steps that check the checksums of earlier steps compare them with the run
  records written when those steps are re-run.
- Several scripts record the checksum of the analysis plan, `02_Methods/Analysis_Plan.md`, which is not part of this
  package. Place a file at that path before running them.
- In the final analysis, the stage labels in the scripts mean: T1, gene lists and network; T1a, tie handling in the
  centrality ranks; T2, coronary scoring; T3, result tables; T3b, publication counts.
- `08_Final_analysis/export_result_tables.py` also reads the column titles of the supplementary tables from the
  folder named by the `MANUSCRIPT_TABLE_TEMPLATES` environment variable. These templates are part of the manuscript
  build, not of this package; the final tables are included.
- Steps before the final analysis are represented by their code and recorded commands; their outputs are not
  included.
- Some scripts of earlier steps also name `analyse_loci.R`, `check_a23_tied_centrality.R`, `coverage_pilot.R` and `rank_locus_benchmark.R`. These scripts are not included because, according to
  the run records, the outputs of the runs that used them do not feed the final analysis.
