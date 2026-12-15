#!/bin/bash
# INPUT_MODE=sfs only: the DFE in s, for one or more mu*L, from a finished run.
#
#   bash scripts/summary/run_scale_s.sh [ul_table.tsv]     (default: $UL_TABLE)
#
# <ul_table.tsv> is tab-separated with a header:  name  mu  L_neutral  [label]
# one row per (dataset, mu, L_neutral) to convert; several rows per dataset give
# the DFE over a range of mutation rates. No refit and no conda environment: it
# reads sumdfe.tsv (and bestpdf_sumdfe.tsv if present) for this SUMMARY_RUN and
# each dataset's best_inference.txt, and writes
#
#   $OUT/summary/<SUMMARY_RUN>/scale_s.<ul_table basename without .tsv>.tsv
#
# The arithmetic and its limits are in scripts/summary/scale_s.py's docstring:
# Na = theta_neutral / (4 mu L_neutral), s = gamma / (2 Na). A changed L_neutral
# here is fine; a changed definition of the sites behind the ratio is a new fit.
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="${REPO_DIR:-$(dirname "$(dirname "$here")")}"
# shellcheck source=../../config/pipeline.conf
source "${REPO_DIR}/config/pipeline.conf"

: "${OUT:?OUT not set}"
: "${FS_RUN:?FS_RUN not set}"
: "${DEMO_RUN:?DEMO_RUN not set}"
: "${DEMO_MODEL:?DEMO_MODEL not set}"
: "${SUMMARY_RUN:?SUMMARY_RUN not set}"
: "${DFE_BINS:?DFE_BINS not set}"
[[ "$INPUT_MODE" == "sfs" ]] || {
  echo "run_scale_s: INPUT_MODE is '${INPUT_MODE}'. A bed run already reports" >&2
  echo "      the DFE in s, through its own mutation tables." >&2
  exit 2; }

if [[ $# -gt 1 ]]; then
  echo "usage: run_scale_s.sh [ul_table.tsv]   (default: \$UL_TABLE)" >&2
  exit 2
fi
ul_table="${1:-${UL_TABLE:-}}"
[[ -n "$ul_table" ]] || {
  echo "run_scale_s: give a ul table (name mu L_neutral [label]) or set UL_TABLE" >&2
  exit 2; }
[[ -s "$ul_table" ]] || { echo "run_scale_s: no such table: ${ul_table}" >&2; exit 1; }

d="${OUT}/summary/${SUMMARY_RUN}"
[[ -s "${d}/sumdfe.tsv" ]] || {
  echo "run_scale_s: no ${d}/sumdfe.tsv; run scripts/summary/run_summary.sh first" >&2
  exit 1; }
out="${d}/scale_s.$(basename "$ul_table" .tsv).tsv"

python3 "${REPO_DIR}/scripts/summary/scale_s.py" \
  --sumdfe "${d}/sumdfe.tsv" --bestpdf "${d}/bestpdf_sumdfe.tsv" \
  --demo-root "${OUT}/demo" --demo-run "${FS_RUN}-${DEMO_MODEL}-${DEMO_RUN}" \
  --ul-table "$ul_table" --bins "$DFE_BINS" --out "$out"
