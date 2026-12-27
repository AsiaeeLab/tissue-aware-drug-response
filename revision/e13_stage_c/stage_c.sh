#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export LC_ALL=en_US.UTF-8 TZ=America/Chicago
export TMPDIR="${DSEN_OUT_DIR:-../../results/revision/e13_stage_c}/tmp"
export TMP="$TMPDIR" TEMP="$TMPDIR" R_HISTFILE="$TMPDIR/Rhistory" XDG_CACHE_HOME="$TMPDIR" R_USER_CACHE_DIR="$TMPDIR"
export PYTHONDONTWRITEBYTECODE=1
cd -- "$(dirname -- "$0")"
exec python3 -c '
import os, sys
args = sys.argv[1:]
if "--test" in args or "--smoke" in args:
    os.sched_setaffinity(0, [24, 25])
    if os.sched_getaffinity(0) != {24, 25}:
        sys.exit("Stage C requires both CPUs 24 and 25")
    print("Stage C CPUs", sorted(os.sched_getaffinity(0)), flush=True)
os.makedirs(os.environ["TMPDIR"], exist_ok=True)
os.execvp("Rscript", ["Rscript", "--vanilla", "stage_c.R"] + args)
' "$@"
