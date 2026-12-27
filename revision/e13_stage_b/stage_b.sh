#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
out="${DSEN_OUT_DIR:-../../results/revision/e13_stage_b}"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export LC_ALL=en_US.UTF-8 TZ=America/Chicago
export TMPDIR="$out/tmp" TEMP="$out/tmp" TMP="$out/tmp" XDG_CACHE_HOME="$out/tmp" R_USER_CACHE_DIR="$out/tmp"
export PYTHONDONTWRITEBYTECODE=1 R_HISTFILE="$out/tmp/Rhistory"
mkdir -p "$TMPDIR"
exec python3 -c '
import os, sys
args = sys.argv[1:]
if "--test" in args or "--smoke" in args:
    allowed = sorted(os.sched_getaffinity(0) - {0, 1})[:2]
    if not allowed:
        sys.exit("No eligible CPUs outside 0,1")
    os.sched_setaffinity(0, allowed)
    print("Stage B CPUs", sorted(os.sched_getaffinity(0)), flush=True)
os.execvp("Rscript", ["Rscript", "--vanilla", "stage_b.R"] + args)
' "$@"
