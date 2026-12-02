#!/bin/bash
# Run the MAGMA gene analysis with a fixed random seed.
set -euo pipefail

inputs=$1
out=$2
logs=$3
shift 3
test "$#" -gt 0
mkdir -p "$out" "$logs"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1

prefix="$out/magma-43042"
label=$(basename "$out")
for chromosome in "$@"; do
    test ! -e "${prefix}.batch${chromosome}_chr.genes.out"
    python - magma --bfile 01_Data/Integrated_Hubs/MAGMA_EUR/g1000_eur \
        --pval "$inputs/magma.pval.tsv" ncol=N --gene-annot "$inputs/magma_annotation.genes.annot" \
        --seed 43042 --batch "$chromosome" chr --out "$prefix" > "$logs/${label}_chr${chromosome}.log" 2>&1 <<'PY'
import resource
import subprocess
import sys

completed = subprocess.run(sys.argv[1:])
print(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss, "maximum resident set size")
sys.exit(completed.returncode)
PY
done
