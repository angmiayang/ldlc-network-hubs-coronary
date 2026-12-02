# Reproducibility package: network hubs at LDL cholesterol loci and coronary atherosclerosis

This package accompanies the article "Post-GWAS Gene Prioritisation at LDL Cholesterol Loci: A Locus-Level
Evaluation of Network Hubs against Coronary Atherosclerosis Evidence" (Mia Yang Ang, Sunway University).
It holds the analysis code, the software environments, the final result tables, key intermediate outputs and the
list of public input files, with checksums. All public data sources were accessed in November 2026.

## Contents

| Folder or file | What it holds |
|---|---|
| `tables_and_figures/` | Final result tables (`00_Source_A27/`) and the code that turns them into Additional file 1 and Figures 1 to 6 |
| `analysis/02_Methods/` | The 104 analysis scripts used to produce the final result tables, and the Conda environment files |
| `analysis/03_Results/27_Standardised_Rerun/` | Key intermediate outputs: gene lists, network, random draws, coronary scoring and colocalisation fits |
| `analysis/input_sources.tsv` | Every public input file read by the analysis: path, size, SHA-256 and download URL |
| `analysis/00_Data/` | The two download indexes read by the analysis |
| `analysis/run_order.tsv` | The commands recorded for each analysis step, run from the analysis folder. Shell variables such as `$network` stand for the step's output folder |
| `FILE_MANIFEST.tsv`, `SHA256SUMS` | Size and SHA-256 of every file in this package |

## Quick check: rebuild the supplementary tables and figures

```bash
cd tables_and_figures
RSCRIPT=/path/to/Rscript bash build_tables_and_figures.sh
```

This writes `02_Supplementary/Additional file 1.xlsx` and `05_Figures/Figure_1.png` to `Figure_6.pdf`. The table
builder reads the workbook back and compares every cell with the result tables. The figure scripts write
`05_Figures/figure_data_checks.log`, which compares every plotted value with the result tables.

## Full analysis

1. Create the Conda environments from `analysis/02_Methods/environment.osx-arm64.lock` (main environment,
   `ejmhg-ldl`), `environment.hubs.osx-arm64.lock` (MAGMA and S-PrediXcan) and `environment.ldsc.osx-arm64.lock`
   (LDSC). The recipes for the locally built LDSC, MAGMA and S-PrediXcan packages are in `LDSC_Conda/` and
   `Integrated_Hub_Conda/`; build them with `conda build` before creating the environments. The analysis ran on macOS (arm64) with Python 3.13.18 and R 4.5.3.
2. Download the files in `analysis/input_sources.tsv` from the providers to the listed paths under `00_Data/` and
   check each SHA-256. The GWAS summary statistics and other public inputs are not redistributed here; their use is
   governed by the providers' terms.
3. Run the steps in `analysis/run_order.tsv` from the `analysis/` folder, in step order. Each step writes to
   `03_Results/<step>/<run>/`. `run_in_env.sh` runs a command inside the `ejmhg-ldl` environment with one thread.
   The final standardised analysis is the `27_Standardised_Rerun` step: lists and network (`run_001`, `run_002`),
   coronary scoring (`run_003`), result tables (`run_004`) and publication counts (`run_005`).

Random seeds: 43042 (bootstrap and uniform random reference) and 43043 (exact-matched random reference).
Betweenness is counted over ordered gene pairs, twice the undirected value from igraph.

## Licence

- Code (all scripts, environment files and build files) is released under the MIT Licence; see `LICENSE`.
- Result tables and intermediate outputs (`tables_and_figures/00_Source_A27/`, `analysis/03_Results/`,
  `analysis/input_sources.tsv`, `analysis/run_order.tsv`) are released under the Creative Commons Attribution 4.0
  International licence (CC BY 4.0); see `LICENSE-DATA.md`.
- The public input data listed in `analysis/input_sources.tsv` are not redistributed and remain under their providers' terms.

## Citation

Please cite the accompanying article. Citation metadata for this package are in `CITATION.cff`.

## Notes

- The table-export step (`run_a27_t3.py`) also reads the column titles of the supplementary tables from the
  manuscript build, which is not part of this package. The scored results it formats are produced by the earlier
  steps, and the final tables are included.
- Upstream steps other than the final standardised analysis are represented by their code and recorded commands;
  their intermediate outputs are not included.
- In the final standardised analysis, the stage labels in the scripts mean: T1, gene lists and network; T1a, tie
  handling in the centrality ranks; T2, coronary scoring; T3, result tables; T3b, publication counts.
- `run_a27_t3.py` reads the column titles of the supplementary tables from the folder named by the
  `MANUSCRIPT_TABLE_TEMPLATES` environment variable.
- Comments, log messages and provenance labels in some analysis scripts were reworded for clarity after the runs.
  No computation was changed, so these files differ from the checksums recorded at run time.
