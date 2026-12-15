#!/usr/bin/env python3
"""Coding front end: a gene set + nonsynonymous / synonymous VCFs -> sfs-mode input.

    python3 coding.py regions --genes <genes.tsv> --set <name> --out-dir <dir>
    python3 coding.py subset  --vcf <in.vcf.gz> --regions <regions.bed> --out <sub.vcf.gz>
    python3 coding.py fs      --vcf <sub.vcf.gz> --popfile <panel> --pop <POP> \
                              --projection <n> --out <x.fs>
    python3 coding.py tables  --genes <genes.tsv> --root <OUT/coding> --fs-run <run> \
                              [--ratio <r>] <set> [<set> ...]

The gene table is tab-separated with a header, one row per gene:

    set  gene_name  chrom  gene_start  gene_end  [uL_syn  uL_nonsyn]

gene_start/gene_end are 1-based and closed. A gene may sit in several sets
(one row per set). uL_syn / uL_nonsyn are the mutational targets of the gene's
synonymous and nonsynonymous sites, per haploid genome per generation: mu*L for
a constant rate, sum(mu_i) for per-site rates. Summed over a set they give

    ratio      = sum(uL_nonsyn) / sum(uL_syn)       (theta_selected / theta_neutral)
    uL_neutral = sum(uL_syn)                         (Na = theta_neutral / (4 uL_neutral))

Without those columns, --ratio gives the ratio and the DFE stays in gamma.
How the gene set, the classes and the targets are defined is the caller's
business: this script only sums what it is given.

The VCFs hold one class each (nonsynonymous / synonymous) and are subset by the
genes' coordinates; overlapping genes are merged first, so no variant is counted
twice. Only biallelic SNPs are kept. The spectrum is built exactly as the bed
route builds it (scripts/sfs/run_sfs_chrom.sh): dadi.Misc.make_data_dict_vcf,
then dadi.Spectrum.from_data_dict(projections=[n], polarized=False).
"""
import argparse
import bisect
import csv
import gzip
import math
import os
import sys

GENE_COLS = ("set", "gene_name", "chrom", "gene_start", "gene_end")
UL_COLS = ("uL_syn", "uL_nonsyn")
BAD_NAME_CHARS = " ,\t/"


def die(msg):
    sys.stderr.write("coding: %s\n" % msg)
    sys.exit(1)


def num(value):
    try:
        v = float(value)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


# ------------------------------------------------------------------ genes --

def read_genes(path):
    """The gene table as a list of dicts; raises ValueError on a bad table."""
    with open(path) as fh:
        rd = csv.DictReader((ln for ln in fh if ln.strip() and not ln.startswith("#")),
                            delimiter="\t")
        cols = rd.fieldnames or []
        missing = [c for c in GENE_COLS if c not in cols]
        if missing:
            raise ValueError("%s has no column(s) %s" % (path, ", ".join(missing)))
        has_ul = [c for c in UL_COLS if c in cols]
        if len(has_ul) == 1:
            raise ValueError("%s has %s but not %s: give both or neither"
                             % (path, has_ul[0], (set(UL_COLS) - set(has_ul)).pop()))
        rows = []
        for i, r in enumerate(rd, start=2):
            r = {k: (v or "").strip() for k, v in r.items() if k is not None}
            s, e = num(r["gene_start"]), num(r["gene_end"])
            if s is None or e is None or s < 1 or e < s or s != int(s) or e != int(e):
                raise ValueError("%s line %d: gene_start=%r gene_end=%r must be "
                                 "1-based integers with start <= end"
                                 % (path, i, r["gene_start"], r["gene_end"]))
            if not r["set"] or any(c in r["set"] for c in BAD_NAME_CHARS):
                raise ValueError("%s line %d: set %r is empty or has a space, comma, "
                                 "tab or /" % (path, i, r["set"]))
            if has_ul:
                for c in UL_COLS:
                    v = num(r[c])
                    if v is None or v < 0:
                        raise ValueError("%s line %d: %s=%r is not a number >= 0"
                                         % (path, i, c, r[c]))
            r["gene_start"], r["gene_end"] = int(s), int(e)
            rows.append(r)
    return rows, bool(has_ul)


def genes_of(rows, name):
    out = [r for r in rows if r["set"] == name]
    keys = [(r["gene_name"], r["chrom"], r["gene_start"], r["gene_end"]) for r in out]
    if len(set(keys)) != len(keys):
        dup = sorted({k for k in keys if keys.count(k) > 1})
        raise ValueError("set '%s' lists a gene twice: %s" % (name, dup[0]))
    return out


def merged_regions(genes):
    """[(chrom, start0, end)] in BED convention, overlapping/adjacent merged."""
    by_chrom = {}
    for g in genes:
        by_chrom.setdefault(g["chrom"], []).append((g["gene_start"] - 1, g["gene_end"]))
    out = []
    for chrom in sorted(by_chrom):
        cur = None
        for s, e in sorted(by_chrom[chrom]):
            if cur and s <= cur[1]:
                cur[1] = max(cur[1], e)
            else:
                if cur:
                    out.append((chrom, cur[0], cur[1]))
                cur = [s, e]
        out.append((chrom, cur[0], cur[1]))
    return out


def set_targets(genes, has_ul):
    """(uL_syn, uL_nonsyn) summed over the set, or (None, None)."""
    if not has_ul:
        return None, None
    return (sum(float(g["uL_syn"]) for g in genes),
            sum(float(g["uL_nonsyn"]) for g in genes))


# ----------------------------------------------------------------- subset --

class Regions:
    """Point lookup in merged BED intervals."""

    def __init__(self, regions):
        self.starts, self.ends = {}, {}
        for chrom, s, e in regions:
            self.starts.setdefault(chrom, []).append(s)
            self.ends.setdefault(chrom, []).append(e)

    def __contains__(self, chrom_pos1):
        chrom, pos1 = chrom_pos1
        starts = self.starts.get(chrom)
        if not starts:
            return False
        i = bisect.bisect_right(starts, pos1 - 1) - 1
        return i >= 0 and pos1 - 1 < self.ends[chrom][i]


def read_bed(path):
    out = []
    with open(path) as fh:
        for ln in fh:
            if ln.strip() and not ln.startswith(("#", "track", "browser")):
                f = ln.rstrip("\n").split("\t")
                out.append((f[0], int(f[1]), int(f[2])))
    return out


def is_biallelic_snp(ref, alt):
    return len(ref) == 1 and len(alt) == 1 and ref.upper() in "ACGT" \
        and alt.upper() in "ACGT" and ref.upper() != alt.upper()


def subset_vcf(vcf, regions, out):
    """Write the records of `vcf` inside `regions`, biallelic SNPs only.

    Returns {"in_regions": n, "kept": n, "dropped_not_snp": n}.
    """
    reg = Regions(regions)
    stats = {"in_regions": 0, "kept": 0, "dropped_not_snp": 0}
    opener = gzip.open if vcf.endswith(".gz") else open
    tmp = out + ".tmp"
    with opener(vcf, "rt") as fi, gzip.open(tmp, "wt") as fo:
        for ln in fi:
            if ln.startswith("#"):
                fo.write(ln)
                continue
            f = ln.split("\t", 5)
            if (f[0], int(f[1])) not in reg:
                continue
            stats["in_regions"] += 1
            if not is_biallelic_snp(f[3], f[4]):
                stats["dropped_not_snp"] += 1
                continue
            stats["kept"] += 1
            fo.write(ln)
    os.replace(tmp, out)
    return stats


# --------------------------------------------------------------------- fs --

def build_fs(vcf, popfile, pop, projection, out):
    """The bed route's call (run_sfs_chrom.sh). Returns segregating sites kept."""
    import dadi
    dd = dadi.Misc.make_data_dict_vcf(vcf, popfile)
    fs = dadi.Spectrum.from_data_dict(dd, [pop], projections=[projection],
                                      polarized=False)
    fs.to_file(out)
    return float(fs.S())


# ----------------------------------------------------------------- tables --

def table_rows(rows, has_ul, names, root, fs_run, ratio):
    """(input_table rows, ul_table rows) for the sets in `names`."""
    inp, ul = [], []
    for name in names:
        genes = genes_of(rows, name)
        if not genes:
            raise ValueError("set '%s' has no genes in the table" % name)
        d = os.path.join(root, name, fs_run)
        syn, nonsyn = set_targets(genes, has_ul)
        if has_ul:
            if syn <= 0:
                raise ValueError("set '%s': sum(uL_syn) is %r" % (name, syn))
            r = nonsyn / syn
            ul.append({"name": name, "uL_neutral": "%.10g" % syn,
                       "label": "coding"})
        else:
            if ratio is None:
                raise ValueError("the gene table has no uL_syn/uL_nonsyn, so "
                                 "--ratio (CODING_RATIO) is needed")
            r = ratio
        inp.append({"name": name,
                    "neutral_fs": os.path.join(d, "neutral.fs"),
                    "selected_fs": os.path.join(d, "selected.fs"),
                    "ratio": "%.10g" % r,
                    "note": "coding: %d genes; ratio from %s"
                            % (len(genes), "uL" if has_ul else "CODING_RATIO")})
    return inp, ul


def write_tsv(path, cols, rows):
    tmp = path + ".tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n",
                           extrasaction="ignore")      # extra gene-table columns
        w.writeheader()
        for r in rows:
            w.writerow(r)
    os.replace(tmp, path)


# ------------------------------------------------------------------- main --

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("regions")
    p.add_argument("--genes", required=True)
    p.add_argument("--set", required=True)
    p.add_argument("--out-dir", required=True)

    p = sub.add_parser("subset")
    p.add_argument("--vcf", required=True)
    p.add_argument("--regions", required=True)
    p.add_argument("--out", required=True)

    p = sub.add_parser("fs")
    p.add_argument("--vcf", required=True)
    p.add_argument("--popfile", required=True)
    p.add_argument("--pop", required=True)
    p.add_argument("--projection", type=int, required=True)
    p.add_argument("--out", required=True)

    p = sub.add_parser("tables")
    p.add_argument("--genes", required=True)
    p.add_argument("--root", required=True)
    p.add_argument("--fs-run", required=True)
    p.add_argument("--ratio", default="")
    p.add_argument("--check", action="store_true",
                   help="validate only; write nothing")
    p.add_argument("sets", nargs="+")

    a = ap.parse_args(argv)
    try:
        if a.cmd == "regions":
            rows, has_ul = read_genes(a.genes)
            genes = genes_of(rows, a.set)
            if not genes:
                raise ValueError("set '%s' is not in %s" % (a.set, a.genes))
            os.makedirs(a.out_dir, exist_ok=True)
            cols = list(GENE_COLS) + (list(UL_COLS) if has_ul else [])
            write_tsv(os.path.join(a.out_dir, "genes.tsv"), cols, genes)
            regs = merged_regions(genes)
            with open(os.path.join(a.out_dir, "regions.bed"), "w") as fh:
                for chrom, s, e in regs:
                    fh.write("%s\t%d\t%d\n" % (chrom, s, e))
            syn, nonsyn = set_targets(genes, has_ul)
            print("%s\t%d genes\t%d regions\t%d bp\tuL_syn=%s\tuL_nonsyn=%s"
                  % (a.set, len(genes), len(regs), sum(e - s for _, s, e in regs),
                     syn if syn is not None else "NA",
                     nonsyn if nonsyn is not None else "NA"))
        elif a.cmd == "subset":
            st = subset_vcf(a.vcf, read_bed(a.regions), a.out)
            print("\t".join("%s=%d" % kv for kv in st.items()))
        elif a.cmd == "fs":
            print("segregating_after_projection=%g" %
                  build_fs(a.vcf, a.popfile, a.pop, a.projection, a.out))
        elif a.cmd == "tables":
            rows, has_ul = read_genes(a.genes)
            ratio = num(a.ratio) if str(a.ratio).strip() else None
            if str(a.ratio).strip() and (ratio is None or ratio <= 0):
                raise ValueError("--ratio=%r is not a positive number" % a.ratio)
            inp, ul = table_rows(rows, has_ul, a.sets, a.root, a.fs_run, ratio)
            if a.check:
                return 0
            ipath = os.path.join(a.root, "input_table.%s.tsv" % a.fs_run)
            write_tsv(ipath, ["name", "neutral_fs", "selected_fs", "ratio", "note"], inp)
            print("INPUT_TABLE=%s" % ipath)
            if ul:
                upath = os.path.join(a.root, "ul_table.%s.tsv" % a.fs_run)
                write_tsv(upath, ["name", "uL_neutral", "label"], ul)
                print("UL_TABLE=%s" % upath)
    except ValueError as e:
        die(str(e))
    return 0


if __name__ == "__main__":
    sys.exit(main())
