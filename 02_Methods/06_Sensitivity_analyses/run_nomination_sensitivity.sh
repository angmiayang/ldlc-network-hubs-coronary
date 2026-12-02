#!/bin/bash
# Run the nomination and ranking sensitivity analyses in order.
set -euo pipefail

out=$1
test ! -e "$out"
mkdir -p "$out/Logs"
date -Iseconds > "$out/Logs/start_time.txt"
python -u 02_Methods/06_Sensitivity_analyses/prepare_nomination_sensitivity.py prepare "$out" > "$out/Logs/prepare.log" 2>&1
Rscript --vanilla 02_Methods/06_Sensitivity_analyses/nomination_sensitivity.R rank "$out" > "$out/Logs/rank.log" 2>&1
python 02_Methods/06_Sensitivity_analyses/prepare_nomination_sensitivity.py seal "$out" > "$out/Logs/seal.log" 2>&1
python 02_Methods/06_Sensitivity_analyses/prepare_nomination_sensitivity.py verify "$out" > "$out/Logs/verify.log" 2>&1
Rscript --vanilla 02_Methods/06_Sensitivity_analyses/nomination_sensitivity.R score "$out" > "$out/Logs/score.log" 2>&1
python 02_Methods/06_Sensitivity_analyses/prepare_nomination_sensitivity.py audit "$out" > "$out/Logs/audit.log" 2>&1
Rscript --vanilla 02_Methods/06_Sensitivity_analyses/plot_nomination_sensitivity.R "$out" > "$out/Logs/plot.log" 2>&1
date -Iseconds > "$out/Logs/completed_time.txt"
