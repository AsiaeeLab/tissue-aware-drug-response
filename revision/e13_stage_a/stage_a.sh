#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
out="${DSEN_OUT_DIR:-../../results/revision/e13_stage_a}"
mkdir -p "$out/tmp"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export LC_ALL=en_US.UTF-8 TZ=America/Chicago
export TMPDIR="$out/tmp" TEMP="$out/tmp" TMP="$out/tmp" XDG_CACHE_HOME="$out/tmp"
export PYTHONDONTWRITEBYTECODE=1 R_HISTFILE="$out/tmp/Rhistory" R_USER_CACHE_DIR="$out/tmp"
exec python3 -c '
import os, sys
args = sys.argv[1:]
if "--test" in args or "--smoke" in args:
    os.sched_setaffinity(0, sorted(os.sched_getaffinity(0))[:2])
print("CPU affinity:", sorted(os.sched_getaffinity(0)), flush=True)
os.execvp("Rscript", ["Rscript", "--vanilla", "stage_a.R"] + args)
' "$@"
