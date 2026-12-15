#!/bin/bash
# INPUT_MODE=sfs only: take in spectra made outside the pipeline.
#
#   bash scripts/input/run_input.sh <name> [name...]
#
# Stands where prep and sfs stand in a bed run. For each name, the row of
# INPUT_TABLE with that name is copied into
#
#   $OUT/input/<name>/<FS_RUN>/neutral.fs     the spectrum the demography is fitted to
#                              selected.fs    the spectrum the DFE is fitted to
#                              inputs.txt     where they came from, their md5, the ratio
#
# and check_input.py writes $OUT/input/check_input.<FS_RUN>.tsv, which the demo
# stage gates on. Every later stage reads the copies, never the originals, so a
# finished run cannot change because a file elsewhere was edited.
#
# INPUT_TABLE is tab-separated with a header line:
#
#   name  neutral_fs  selected_fs  ratio  [note]
#
#   name         the dataset key; every output directory is named by it
#   neutral_fs   folded 1-D dadi spectrum of the neutral class (e.g. synonymous)
#   selected_fs  folded 1-D dadi spectrum of the selected class (e.g. missense),
#                same sample size
#   ratio        theta_selected / theta_neutral = (mu*L)_selected / (mu*L)_neutral,
#                the mutational target of the selected class over that of the
#                neutral class. A single per-site mu cancels; the lengths do not
#   note         free text, copied into inputs.txt
#
# No mu*L of its own: the DFE comes out in gamma = 2*Na*s, and
# scripts/summary/run_scale_s.sh converts it to s for any mu*L afterwards,
# without refitting. docs/INPUT_SFS.md.
#
# A dataset already taken in under this FS_RUN is left alone if the files are
# identical, and refused if they differ, unless FORCE=1. A changed input is a
# new FS_RUN.
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="${REPO_DIR:-$(dirname "$(dirname "$here")")}"
# shellcheck source=../../config/pipeline.conf
source "${REPO_DIR}/config/pipeline.conf"
# shellcheck source=inputs.sh
source "${REPO_DIR}/scripts/input/inputs.sh"

: "${OUT:?OUT not set}"
: "${FS_RUN:?FS_RUN not set: it keys the input directory}"
: "${INPUT_TABLE:?INPUT_TABLE not set: the table of spectra to take in}"
: "${PROJECTION:?PROJECTION not set}"
: "${MIN_SNPS:?MIN_SNPS not set}"
[[ "$INPUT_MODE" == "sfs" ]] || {
  echo "run_input: INPUT_MODE is '${INPUT_MODE}'; this stage is for INPUT_MODE=sfs" >&2
  exit 2; }

if [[ $# -eq 0 ]]; then
  echo "usage: run_input.sh <name> [name...]" >&2
  exit 2
fi
[[ -s "$INPUT_TABLE" ]] || { echo "run_input: INPUT_TABLE missing: ${INPUT_TABLE}" >&2; exit 1; }

md5_of() { python3 -c 'import hashlib,sys; print(hashlib.md5(open(sys.argv[1],"rb").read()).hexdigest())' "$1"; }

# One line per requested name: name<TAB>neutral<TAB>selected<TAB>ratio<TAB>note.
# Header columns are found by name, so their order does not matter.
rows="$(python3 - "$INPUT_TABLE" "$@" <<'PY'
import csv, sys
table, names = sys.argv[1], sys.argv[2:]
with open(table) as fh:
    rd = csv.DictReader((ln for ln in fh if ln.strip() and not ln.startswith("#")),
                        delimiter="\t")
    need = {"name", "neutral_fs", "selected_fs", "ratio"}
    missing = need - set(rd.fieldnames or [])
    if missing:
        sys.exit("run_input: %s has no column(s) %s" % (table, ", ".join(sorted(missing))))
    seen = {}
    for r in rd:
        n = r["name"].strip()
        if n in seen:
            sys.exit("run_input: %s lists '%s' twice" % (table, n))
        seen[n] = r
for n in names:
    if n not in seen:
        sys.exit("run_input: '%s' is not in %s" % (n, table))
    if "/" in n or n in (".", ".."):
        sys.exit("run_input: '%s' cannot be a directory name" % n)
    r = seen[n]
    for col in ("neutral_fs", "selected_fs"):
        if not r[col].strip().startswith("/"):
            sys.exit("run_input: '%s': %s must be an absolute path, not %r"
                     % (n, col, r[col].strip()))
    print("\t".join([n, r["neutral_fs"].strip(), r["selected_fs"].strip(),
                     r["ratio"].strip(), (r.get("note") or "").strip()]))
PY
)"

failed=0
refused=()     # names not taken in: check_input.py marks them FAIL, so the gate stops
while IFS=$'\t' read -r name neu sel ratio note; do
  for f in "$neu" "$sel"; do
    [[ -s "$f" ]] || { echo "run_input: ${name}: no such spectrum: ${f}" >&2
                       failed=1; refused+=(--refused "$name"); continue 2; }
  done
  dfepipe_inputs "$name"
  if [[ -d "$IN_DIR" && "${FORCE:-0}" != "1" ]]; then
    if cmp -s "$neu" "$IN_NEU_FS" && cmp -s "$sel" "$IN_SEL_FS" \
       && [[ "$(awk -F'\t' '$1 == "ratio" {print $2}' "${IN_DIR}/inputs.txt")" == "$ratio" ]]; then
      echo "run_input: ${name}: already taken in, identical: ${IN_DIR}"
      continue
    fi
    echo "run_input: ${name}: ${IN_DIR} holds different inputs." >&2
    echo "      A changed input is a new FS_RUN; FORCE=1 replaces it." >&2
    failed=1
    refused+=(--refused "$name")
    continue
  fi
  mkdir -p "$IN_DIR"
  cp "$neu" "$IN_NEU_FS"
  cp "$sel" "$IN_SEL_FS"
  { printf 'name\t%s\n' "$name"
    printf 'ratio\t%s\n' "$ratio"
    printf 'neutral_source\t%s\n' "$neu"
    printf 'neutral_md5\t%s\n' "$(md5_of "$IN_NEU_FS")"
    printf 'selected_source\t%s\n' "$sel"
    printf 'selected_md5\t%s\n' "$(md5_of "$IN_SEL_FS")"
    printf 'input_table\t%s\n' "$INPUT_TABLE"
    printf 'note\t%s\n' "$note"
    printf 'date\t%s\n' "$(date -Iseconds 2>/dev/null || date)"
  } > "${IN_DIR}/inputs.txt"
  echo "run_input: ${name}: taken in to ${IN_DIR}"
done <<< "$rows"

if ! python3 "${REPO_DIR}/scripts/checks/check_input.py" \
       --out "${OUT}/input" --fs-run "$FS_RUN" \
       --projection "$PROJECTION" --min-snps "$MIN_SNPS" \
       ${refused[@]+"${refused[@]}"} "$@"; then
  failed=1
fi
exit "$failed"
