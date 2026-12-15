#!/usr/bin/env python3
"""Check the inputs of an INPUT_MODE=sfs run: what run_input.sh copied in.

One row per dataset, written to $OUT/input/check_input.<FS_RUN>.tsv. It stands
where check_prep and check_sfs stand in a bed run, so the demo stage gates on it.

FAIL, and the chain stops:
    a spectrum or inputs.txt missing or unreadable
    a spectrum that is not one-dimensional
    a spectrum that is not folded - this route fits folded spectra only, with
        --nomisid, so an unfolded one would be fitted under a model that
        assumes the ancestral allele is never wrong
    a sample size different from PROJECTION, which the cache is built for
    neutral and selected spectra of different sample sizes
    ratio missing, not a number, or not positive
    fewer than MIN_SNPS segregating sites in either spectrum - the same floor,
        and the same reason, as check_sfs

WARN:
    ratio outside 0.1-10. Not wrong, but missense/synonymous is about 2-3 and
        an order of magnitude off usually means the two lengths were swapped
        or one was given in different units

The spectra are read as text, not through dadi, so this check runs without the
conda environment. The format is dadi's own (Spectrum.to_file): '#' comment
lines, a line of dimensions followed by 'folded' or 'unfolded', a data line,
and a mask line where 1 means masked. dadi treats a header with neither word as
unfolded, and so does this.
"""
import argparse
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from checkfile import write_check  # noqa: E402

RATIO_WARN_LOW = 0.1
RATIO_WARN_HIGH = 10.0


def read_fs(path):
    """(dims, folded, data, mask) from a dadi .fs file; mask is None if absent."""
    with open(path) as fh:
        lines = [ln.strip() for ln in fh if ln.strip()]
    lines = [ln for ln in lines if not ln.startswith("#")]
    if len(lines) < 2:
        raise ValueError("expected a header line and a data line")
    head = lines[0].split()
    dims = []
    for tok in head:
        try:
            dims.append(int(tok))
        except ValueError:
            break
    if not dims:
        raise ValueError("the header line %r has no dimensions" % lines[0])
    folded = "folded" in head
    data = [float(v) for v in lines[1].split()]
    mask = [int(v) for v in lines[2].split()] if len(lines) > 2 else None
    size = 1
    for d in dims:
        size *= d
    if len(data) != size:
        raise ValueError("%d values for dimensions %s" % (len(data), dims))
    if mask is not None and len(mask) != size:
        raise ValueError("%d mask values for dimensions %s" % (len(mask), dims))
    return dims, folded, data, mask


def segregating(data, mask):
    """Sum of the unmasked entries. Without a mask, the two corners are dropped,
    as dadi's from_file(mask_corners=True) does."""
    if mask is None:
        return sum(data[1:-1])
    return sum(v for v, m in zip(data, mask) if not m)


def read_inputs_txt(path):
    out = {}
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if "\t" in line:
                k, v = line.split("\t", 1)
                out[k] = v
    return out


def check_dataset(name, in_dir, projection, min_snps):
    row = {"item": name, "status": "PASS", "n_neutral": "NA", "n_selected": "NA",
           "snps_neutral": "NA", "snps_selected": "NA", "ratio": "NA", "reason": ""}
    fails, warns = [], []

    try:
        info = read_inputs_txt(os.path.join(in_dir, "inputs.txt"))
    except OSError as exc:
        info = {}
        fails.append("inputs.txt unreadable: %s" % exc)

    ratio = None
    if "ratio" in info:
        try:
            ratio = float(info["ratio"])
        except ValueError:
            pass
        row["ratio"] = info["ratio"]
    if ratio is None or not math.isfinite(ratio) or ratio <= 0:
        fails.append("ratio %r is not a positive number" % info.get("ratio"))
    elif not RATIO_WARN_LOW <= ratio <= RATIO_WARN_HIGH:
        warns.append("ratio %g is outside %g-%g: check the two lengths"
                     % (ratio, RATIO_WARN_LOW, RATIO_WARN_HIGH))

    ns = {}
    for kind in ("neutral", "selected"):
        path = os.path.join(in_dir, kind + ".fs")
        try:
            dims, folded, data, mask = read_fs(path)
        except (OSError, ValueError) as exc:
            fails.append("%s.fs unreadable: %s" % (kind, exc))
            continue
        if len(dims) != 1:
            fails.append("%s.fs has %d dimensions; only 1 is supported"
                         % (kind, len(dims)))
            continue
        n = dims[0] - 1
        ns[kind] = n
        snps = segregating(data, mask)
        row["n_" + kind] = n
        row["snps_" + kind] = "%g" % snps
        if not folded:
            fails.append("%s.fs is unfolded; this route fits folded spectra only"
                         % kind)
        if n != projection:
            fails.append("%s.fs has sample size %d, PROJECTION is %d"
                         % (kind, n, projection))
        if snps < min_snps:
            fails.append("%s.fs has %g segregating sites, below MIN_SNPS=%d"
                         % (kind, snps, min_snps))
    if len(ns) == 2 and ns["neutral"] != ns["selected"]:
        fails.append("sample sizes differ: neutral %d, selected %d"
                     % (ns["neutral"], ns["selected"]))

    if fails:
        row["status"] = "FAIL"
    elif warns:
        row["status"] = "WARN"
    row["reason"] = "; ".join(fails + warns)
    return row


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", required=True, help="the input output root, $OUT/input")
    ap.add_argument("--fs-run", required=True)
    ap.add_argument("--projection", type=int, required=True)
    ap.add_argument("--min-snps", type=int, required=True)
    ap.add_argument("--refused", action="append", default=[], metavar="NAME",
                    help="a name run_input.sh did not take in (missing source, or "
                         "different from what is already there): FAIL whatever "
                         "copy sits in its directory, so no stage runs on it")
    ap.add_argument("names", nargs="+")
    a = ap.parse_args(argv)

    rows = []
    for n in a.names:
        r = check_dataset(n, os.path.join(a.out, n, a.fs_run), a.projection,
                          a.min_snps)
        if n in a.refused:
            r["status"] = "FAIL"
            r["reason"] = ("run_input refused this input (see its log); any copy "
                           "here is not the one the table names")
        rows.append(r)
    os.makedirs(a.out, exist_ok=True)   # nothing taken in yet when every input failed
    path = os.path.join(a.out, "check_input.%s.tsv" % a.fs_run)
    write_check(path, rows)
    for r in rows:
        print("  %s %s  n=%s/%s  snps=%s/%s  ratio=%s  %s"
              % (r["status"], r["item"], r["n_neutral"], r["n_selected"],
                 r["snps_neutral"], r["snps_selected"], r["ratio"], r["reason"]))
    print("check_input: wrote %s" % path)
    return 1 if any(r["status"] == "FAIL" for r in rows) else 0


if __name__ == "__main__":
    sys.exit(main())
