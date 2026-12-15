#!/usr/bin/env python3
"""INPUT_MODE=sfs: turn a DFE fitted in gamma into a DFE in s, for given mu*L.

    python3 scale_s.py --sumdfe <sumdfe.tsv> --demo-root <OUT>/demo \
        --demo-run <FS_RUN>-<DEMO_MODEL>-<DEMO_RUN> --ul-table <ul.tsv> \
        --bins "0 1e-05 0.0001 0.001 0.01 0.5 inf" [--bestpdf <bestpdf_sumdfe.tsv>] \
        --out <scale_s.tsv>

No refit. The fit sees only theta_selected / theta_neutral, so its shape, scale
(in gamma = 2*Na*s) and pneu do not depend on mu*L. mu*L enters only through Na:

    Na      = theta_neutral / (4 * mu * L_neutral)
    scale_s = scale_gamma / (2 * Na)       (gamma = 2*Nref*s: dadi PhiManip.phi_1D)

theta_neutral is the demographic fit's theta (best_inference.txt), mu the
per-site, per-generation mutation rate and L_neutral the number of neutral
sites the neutral spectrum was counted over - the same Na = theta/(4*u*L) that
run_bestdemo.sh computes from the fsmut table in a bed run. The bins in |s| are
then the rule run_bestdfe.sh uses: the gamma CDF over the edges, times (1-pneu),
with pneu added to the first bin.

What this cannot do: a different *definition* of L_selected or L_neutral changes
the ratio the fit was made with, and that is a new fit, not a rescaling.

--ul-table is tab-separated with a header:  name  uL_neutral  [label]
(uL_neutral = mu*L_neutral, or sum(mu_i), per haploid per generation), or the
older  name  mu  L_neutral  [label].  Several rows per name give the DFE in s
over a range of mutational targets.
"""
import argparse
import csv
import math
import os
import sys

from scipy.stats import gamma as gamma_dist

PDF_PARAMS = {"gamma": ("shape", "scale"), "neugamma": ("shape", "scale", "pneu")}


def die(msg):
    sys.stderr.write("scale_s: %s\n" % msg)
    sys.exit(1)


def num(value):
    try:
        v = float(value)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(
            (ln for ln in fh if ln.strip() and not ln.startswith("#")),
            delimiter="\t"))


def read_theta(best_inference):
    """theta from a best_inference.txt, or None."""
    try:
        with open(best_inference) as fh:
            for line in fh:
                key, _, value = line.strip().partition(":")
                if key == "theta":
                    return num(value)
    except OSError:
        pass
    return None


def na_from(theta, mu, l_neutral):
    return theta / (4.0 * mu * l_neutral)


def ul_of(u):
    """(mu, L_neutral, uL_neutral) from a ul-table row.

    uL_neutral (per haploid per generation: mu*L, or sum(mu_i) for per-site
    rates) is used when given; otherwise mu * L_neutral. mu and L_neutral come
    back as None when only uL_neutral was given.
    """
    raw = (u.get("uL_neutral") or "").strip()
    if raw:
        ul = num(raw)
        if ul is None or ul <= 0:
            raise ValueError("uL_neutral=%r must be positive" % raw)
        return None, None, ul
    mu, l_neu = num(u.get("mu")), num(u.get("L_neutral"))
    if mu is None or mu <= 0 or l_neu is None or l_neu <= 0:
        raise ValueError("needs uL_neutral, or mu=%r and L_neutral=%r both positive"
                         % (u.get("mu"), u.get("L_neutral")))
    return mu, l_neu, mu * l_neu


def s_bins(shape, scale_s, pneu, edges):
    """Proportion of mutations per |s| bin, as run_bestdfe.sh discretises."""
    cdf = [gamma_dist.cdf(e, shape, 0, scale=scale_s) for e in edges]
    values = [(cdf[j + 1] - cdf[j]) * (1 - pneu) for j in range(len(edges) - 1)]
    values[0] += pneu
    return values


def rows_for(sumdfe, thetas, ul_rows, edges, chosen=None):
    """One output row per (name, mu, L_neutral, fitted pdf)."""
    labels = ["%s <= |s| < %s" % (edges[j], edges[j + 1])
              for j in range(len(edges) - 1)]
    by_name = {r["outputbase"]: r for r in sumdfe}
    out = []
    for u in ul_rows:
        name = u["name"].strip()
        if name not in by_name:
            die("'%s' from the ul table has no row in sumdfe.tsv" % name)
        try:
            mu, l_neu, ul = ul_of(u)
        except ValueError as e:
            die("'%s': %s" % (name, e))
        theta = thetas.get(name)
        if theta is None:
            die("'%s': no theta in its best_inference.txt" % name)
        na = theta / (4.0 * ul)
        row_in = by_name[name]
        for pdf, params in PDF_PARAMS.items():
            vals = {p: num(row_in.get("%s_%s" % (pdf, p))) for p in params}
            if vals["shape"] is None or vals["scale"] is None:
                continue                      # pdf not fitted in this run
            pneu = vals.get("pneu") or 0.0
            scale_s = vals["scale"] / (2 * na)
            row = {
                "name": name, "label": (u.get("label") or "").strip() or "NA",
                "mu": "NA" if mu is None else mu,
                "L_neutral": "NA" if l_neu is None else l_neu, "ul_neutral": ul,
                "theta_neutral": theta, "Na": na, "pdf": pdf,
                "chosen_pdf": (chosen or {}).get(name, "NA"),
                "ll": row_in.get("ll_%s" % pdf, "NA"),
                "shape": vals["shape"], "scale_gamma": vals["scale"],
                "pneu": pneu if pdf == "neugamma" else "NA",
                "scale_s": scale_s, "mean_abs_s": vals["shape"] * scale_s,
            }
            row.update(zip(labels, s_bins(vals["shape"], scale_s, pneu, edges)))
            out.append(row)
    return out, labels


def read_chosen(path):
    """{name: chosen pdf} from bestpdf_sumdfe.tsv's pdf_plotting_* column."""
    if not path or not os.path.exists(path):
        return None
    rows = read_tsv(path)
    if not rows:
        return None
    col = next((c for c in rows[0] if c.startswith("pdf_plotting_")), None)
    if col is None:
        return None
    return {r["outputbase"]: r[col] for r in rows}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--sumdfe", required=True)
    ap.add_argument("--bestpdf", default="")
    ap.add_argument("--demo-root", required=True, help="$OUT/demo")
    ap.add_argument("--demo-run", required=True,
                    help="<FS_RUN>-<DEMO_MODEL>-<DEMO_RUN>")
    ap.add_argument("--ul-table", required=True)
    ap.add_argument("--bins", required=True, help="DFE_BINS, in |s|")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)

    edges = [float(b) for b in a.bins.split()]
    if len(edges) < 2:
        die("--bins needs at least two edges")
    sumdfe = read_tsv(a.sumdfe)
    ul_rows = read_tsv(a.ul_table)
    if ul_rows:
        cols = set(ul_rows[0])
        if "name" not in cols or not ("uL_neutral" in cols
                                      or {"mu", "L_neutral"} <= cols):
            die("%s needs a 'name' column and 'uL_neutral', or 'mu' and "
                "'L_neutral'" % a.ul_table)
    thetas = {}
    for u in ul_rows:
        name = u["name"].strip()
        if name not in thetas:
            thetas[name] = read_theta(os.path.join(
                a.demo_root, name, a.demo_run, "best_inference.txt"))

    rows, labels = rows_for(sumdfe, thetas, ul_rows, edges,
                            chosen=read_chosen(a.bestpdf))
    cols = ["name", "label", "mu", "L_neutral", "ul_neutral", "theta_neutral",
            "Na", "pdf", "chosen_pdf", "ll", "shape", "scale_gamma", "pneu",
            "scale_s", "mean_abs_s"] + labels
    tmp = a.out + ".tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    os.replace(tmp, a.out)
    print("scale_s: %d row(s) -> %s" % (len(rows), a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
