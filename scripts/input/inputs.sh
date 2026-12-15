#!/bin/bash
# Sourced by every stage from demo onward. Says where one dataset's inputs are,
# whichever INPUT_MODE the run uses, so no stage builds these paths itself.
#
#   dfepipe_inputs <bed or dataset name>
#
# sets
#   IN_BASE     the key every output directory is named by: the bed's basename
#               without .bed (bed mode), or the dataset name (sfs mode)
#   IN_LABEL    the stem output files are named with: the historical
#               "<short>_<CTRL_TAG>.chrs_1t22" (bed), the dataset name (sfs)
#   IN_DIR      the directory holding the spectra
#   IN_NEU_FS   the neutral spectrum the demography is fitted to
#   IN_SEL_FS   the spectrum the DFE is fitted to
#   IN_NEU_MUT  bed mode: the control mutation table (u, L). Empty in sfs mode
#   IN_SEL_MUT  bed mode: the target mutation table.            Empty in sfs mode
#   IN_RATIO    sfs mode: theta_selected / theta_neutral, as the input stage
#               recorded it. Empty in bed mode, where the stages compute it from
#               the two mutation tables exactly as before
#
# and two helpers for the reporting stages:
#   dfepipe_bins       the DFE bin edges: DFE_BINS (|s|) or DFE_BINS_GAMMA (|gamma|)
#   dfepipe_bins_unit  "s" or "gamma"
#
# bed mode reproduces, character for character, the names run_concat.sh writes:
# prep's "s.nc_exHET_noq.<base>" with the "s.nc_" and then "nc_" prefixes dropped.

dfepipe_inputs() {
  : "${OUT:?OUT not set}"
  : "${FS_RUN:?FS_RUN not set}"
  local arg="$1" short
  IN_BASE="$(basename "$arg" .bed)"
  case "${INPUT_MODE:-bed}" in
    bed)
      : "${CTRL_TAG:?CTRL_TAG not set}"
      short="s.nc_exHET_noq.${IN_BASE}"
      short="${short/s.nc_/}"
      short="${short/nc_/}"
      IN_LABEL="${short}_${CTRL_TAG}.chrs_1t22"
      IN_DIR="${OUT}/sfs/${IN_BASE}/${FS_RUN}"
      IN_NEU_FS="${IN_DIR}/quiecent_ctrl.${IN_LABEL}.fs"
      IN_SEL_FS="${IN_DIR}/has_qui.${IN_LABEL}.fs"
      IN_NEU_MUT="${IN_DIR}/fsmut.quiecent_ctrl.${IN_LABEL}.tab"
      IN_SEL_MUT="${IN_DIR}/fsmut.has_qui.${IN_LABEL}.tab"
      IN_RATIO=""
      ;;
    sfs)
      IN_LABEL="$IN_BASE"
      IN_DIR="${OUT}/input/${IN_BASE}/${FS_RUN}"
      IN_NEU_FS="${IN_DIR}/neutral.fs"
      IN_SEL_FS="${IN_DIR}/selected.fs"
      IN_NEU_MUT=""
      IN_SEL_MUT=""
      IN_RATIO="$(awk -F'\t' '$1 == "ratio" {print $2; exit}' \
                    "${IN_DIR}/inputs.txt" 2>/dev/null || true)"
      ;;
    *)
      echo "dfepipe_inputs: INPUT_MODE='${INPUT_MODE}' is not bed or sfs" >&2
      return 2
      ;;
  esac
}

dfepipe_bins() {
  if [[ "${INPUT_MODE:-bed}" == "sfs" ]]; then
    echo "${DFE_BINS_GAMMA:?DFE_BINS_GAMMA not set}"
  else
    echo "${DFE_BINS:?DFE_BINS not set}"
  fi
}

dfepipe_bins_unit() {
  if [[ "${INPUT_MODE:-bed}" == "sfs" ]]; then echo gamma; else echo s; fi
}
