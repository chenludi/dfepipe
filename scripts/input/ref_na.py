#!/usr/bin/env python3
"""INPUT_MODE=sfs with an |s| cache marker: the Na that sets the cache bounds.

    python3 ref_na.py --name <dataset> --best <best_inference.txt> \
        [--na-ref <Na>] [--ul-table <ul.tsv> [--ul-ref <label>]]

Prints one line, `<Na>\t<source>`. A given --na-ref wins. Otherwise the
--ul-table row for --name whose label is --ul-ref (or the name's only row when
--ul-ref is empty) gives Na = theta_neutral / (4 * mu * L_neutral), theta from
--best. This Na sets the cache's gamma bounds (2*s*Na) and nothing else: the DFE
is still fitted and reported in gamma, and run_scale_s.sh converts it to s for
any mu*L afterwards.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))), "summary"))
from scale_s import na_from, num, read_theta, read_tsv  # noqa: E402


def die(msg):
    sys.stderr.write("ref_na: %s\n" % msg)
    sys.exit(1)


def ref_na(name, best, na_ref="", ul_table="", ul_ref=""):
    """(Na, source) for one dataset; raises ValueError with the reason."""
    if str(na_ref).strip():
        na = num(na_ref)
        if na is None or na <= 0:
            raise ValueError("NA_REF=%r is not a positive number" % na_ref)
        return na, "NA_REF"
    if not str(ul_table).strip():
        raise ValueError("an |s| cache marker needs Na: set NA_REF, or UL_TABLE "
                         "(and UL_REF if a name has several rows)")
    rows = [r for r in read_tsv(ul_table) if r.get("name", "").strip() == name]
    if ul_ref:
        rows = [r for r in rows if (r.get("label") or "").strip() == ul_ref]
    if len(rows) != 1:
        raise ValueError("%s has %d rows for name '%s'%s; need exactly one"
                         % (ul_table, len(rows), name,
                            " and label '%s'" % ul_ref if ul_ref else
                            " (set UL_REF to pick one)"))
    mu, l_neu = num(rows[0].get("mu")), num(rows[0].get("L_neutral"))
    if mu is None or mu <= 0 or l_neu is None or l_neu <= 0:
        raise ValueError("'%s': mu=%r and L_neutral=%r must both be positive"
                         % (name, rows[0].get("mu"), rows[0].get("L_neutral")))
    theta = read_theta(best)
    if theta is None:
        raise ValueError("no theta in %s" % best)
    label = (rows[0].get("label") or "").strip() or "NA"
    return na_from(theta, mu, l_neu), "UL_TABLE:%s:label=%s" % (ul_table, label)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--name", required=True)
    ap.add_argument("--best", required=True)
    ap.add_argument("--na-ref", default="")
    ap.add_argument("--ul-table", default="")
    ap.add_argument("--ul-ref", default="")
    a = ap.parse_args(argv)
    try:
        na, source = ref_na(a.name, a.best, a.na_ref, a.ul_table, a.ul_ref)
    except ValueError as e:
        die(str(e))
    print("%.10g\t%s" % (na, source))


if __name__ == "__main__":
    main()
