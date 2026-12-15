#!/bin/bash
# Coding front end: gene sets + nonsynonymous / synonymous VCFs -> the input
# table INPUT_MODE=sfs starts from. docs/CODING.md.
#
#   bash scripts/coding/run_coding.sh <set> [<set> ...]
#
# Needs (pipeline.conf / site profile):
#   CODING_GENES       set  gene_name  chrom  gene_start  gene_end  [uL_syn  uL_nonsyn]
#                      1-based closed coordinates; uL per haploid per generation
#   CODING_NONSYN_VCF  variants of the selected class (e.g. missense), bgzipped or plain
#   CODING_SYN_VCF     variants of the neutral class (e.g. synonymous)
#   POPFILE, POP       dadi's sample -> population panel and the population, as
#                      the bed route uses them
#   PROJECTION         haploid sample size the spectra are projected to
#   CODING_RATIO       only when the gene table has no uL columns
#
# For each set, in $OUT/coding/<set>/<FS_RUN>/:
#   genes.tsv, regions.bed   the set's genes and their merged coordinates
#   neutral.fs, selected.fs  folded, projected (dadi, as run_sfs_chrom.sh)
#   counts.tsv               variants in the regions, kept as biallelic SNPs,
#                            and segregating sites left after projection
#   spec.txt                 inputs and settings
# The subset VCFs live in a .scratch directory removed on exit. Then, once for
# all sets given:
#   $OUT/coding/input_table.<FS_RUN>.tsv   -> INPUT_TABLE
#   $OUT/coding/ul_table.<FS_RUN>.tsv      -> UL_TABLE (only with uL columns)
#
# A set with a finished spectrum is refused unless FORCE=1: a changed gene set
# or VCF is a new FS_RUN. DRY_RUN=1 checks the inputs and writes genes.tsv and
# regions.bed, but builds no spectrum (no dadi needed).
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="${REPO_DIR:-$(dirname "$(dirname "$here")")}"
# shellcheck source=../../config/pipeline.conf
source "${REPO_DIR}/config/pipeline.conf"
# shellcheck source=../../config/env.sh
source "${REPO_DIR}/config/env.sh"

: "${OUT:?OUT not set}"
: "${FS_RUN:?FS_RUN not set: the run name the spectra are filed under}"
: "${PROJECTION:?PROJECTION not set}"
: "${CODING_GENES:?CODING_GENES not set: the gene table (set gene_name chrom gene_start gene_end [uL_syn uL_nonsyn])}"
: "${CODING_NONSYN_VCF:?CODING_NONSYN_VCF not set: the selected-class VCF}"
: "${CODING_SYN_VCF:?CODING_SYN_VCF not set: the neutral-class VCF}"
: "${POPFILE:?POPFILE not set: dadi sample -> population panel}"
: "${POP:?POP not set: the population in POPFILE}"

if [[ $# -eq 0 ]]; then
  echo "usage: run_coding.sh <set> [<set> ...]" >&2
  exit 2
fi
py="${REPO_DIR}/scripts/coding/coding.py"

for f in "$CODING_GENES" "$CODING_NONSYN_VCF" "$CODING_SYN_VCF" "$POPFILE"; do
  [[ -s "$f" ]] || { echo "run_coding: missing or empty input: $f" >&2; exit 1; }
done
grep -qw -- "$POP" "$POPFILE" || {
  echo "run_coding: POP='${POP}' does not appear in ${POPFILE}" >&2; exit 1; }

root="${OUT}/coding"

# ---------------------------------------------------------------- preflight --
# Every set's genes and regions first, and the tables (which also check the
# ratio), so a typo in the last set does not surface after the first spectra.
for s in "$@"; do
  d="${root}/${s}/${FS_RUN}"
  if [[ -s "${d}/selected.fs" && "${FORCE:-0}" != "1" ]]; then
    echo "run_coding: ${s}: ${d} already has spectra. A changed gene set or VCF" >&2
    echo "      is a new FS_RUN; FORCE=1 rebuilds it." >&2
    exit 1
  fi
done
for s in "$@"; do
  python3 "$py" regions --genes "$CODING_GENES" --set "$s" \
          --out-dir "${root}/${s}/${FS_RUN}"
done
python3 "$py" tables --check --genes "$CODING_GENES" --root "$root" \
        --fs-run "$FS_RUN" --ratio "${CODING_RATIO:-}" "$@"

if [[ "${DRY_RUN:-0}" == "1" ]]; then
  echo "run_coding: DRY_RUN=1: inputs checked, genes.tsv and regions.bed written;"
  echo "      no spectrum built."
  exit 0
fi

activate_conda

# ------------------------------------------------------------------ spectra --
for s in "$@"; do
  d="${root}/${s}/${FS_RUN}"
  scratch="${d}/.scratch"
  rm -rf "$scratch"; mkdir -p "$scratch"
  trap 'rm -rf "$scratch"' EXIT
  {
    printf 'class\tvcf\tcounts\n'
    for cls in selected neutral; do
      if [[ "$cls" == "selected" ]]; then vcf="$CODING_NONSYN_VCF"; else vcf="$CODING_SYN_VCF"; fi
      sub="${scratch}/${cls}.vcf.gz"
      st="$(python3 "$py" subset --vcf "$vcf" --regions "${d}/regions.bed" --out "$sub")"
      fsl="$(python3 "$py" fs --vcf "$sub" --popfile "$POPFILE" --pop "$POP" \
               --projection "$PROJECTION" --out "${d}/${cls}.fs")"
      printf '%s\t%s\t%s %s\n' "$cls" "$vcf" "$st" "$fsl"
    done
  } > "${d}/counts.tsv"
  rm -rf "$scratch"; trap - EXIT

  { echo "set=${s}"
    echo "FS_RUN=${FS_RUN}"
    echo "CODING_GENES=${CODING_GENES}"
    echo "CODING_NONSYN_VCF=${CODING_NONSYN_VCF}"
    echo "CODING_SYN_VCF=${CODING_SYN_VCF}"
    echo "CODING_RATIO=${CODING_RATIO:-}"
    echo "POPFILE=${POPFILE}"
    echo "POP=${POP}"
    echo "projection=${PROJECTION}"
    echo "folded=1"
    echo "host=$(hostname)"
    echo "date=$(date -Iseconds 2>/dev/null || date)"
  } > "${d}/spec.txt"
  echo "run_coding: ${s}:"; sed 's/^/      /' "${d}/counts.tsv"
done

python3 "$py" tables --genes "$CODING_GENES" --root "$root" --fs-run "$FS_RUN" \
        --ratio "${CODING_RATIO:-}" "$@"
echo "run_coding: next, with INPUT_MODE=sfs and the INPUT_TABLE (and UL_TABLE) above:"
echo "      bash scripts/chains/run_all.sh $*"
