#!/usr/bin/env bash
# Apply caps after slot has set its environment, before R loads BLAS.
set -euo pipefail
cd -- "$(dirname -- "$0")"
out="${DSEN_OUT_DIR:-../../results/revision/e13_main}"
mkdir -p "$out/tmp"
export TMPDIR="$out/tmp" TEMP="$out/tmp" TMP="$out/tmp" XDG_CACHE_HOME="$out/tmp"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TZ=America/Chicago PYTHONDONTWRITEBYTECODE=1 R_HISTFILE="$out/tmp/Rhistory"
case "${1:-}" in
  --test) shift; exec python3 -c '
import os, sys
os.sched_setaffinity(0, sorted(os.sched_getaffinity(0))[:2])
os.execvp("Rscript", ["Rscript", "test_e13.R"] + sys.argv[1:])
' "$@" ;;
  --smoke) shift; exec Rscript run_smoke_e13.R "$@" ;;
  --all) exec Rscript run_e13.R "$@" ;;
  *) echo "Usage: $0 --test | (--smoke | --all) [--workers N] [--report-only]" >&2; exit 2 ;;
esac
