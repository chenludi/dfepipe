"""Coding front end (scripts/coding/): gene sets + one VCF per class -> sfs input.

Tested without dadi: the gene table, merged regions and their 1-based edges,
the VCF subset (biallelic SNPs only, no double counting), the ratio and
uL_neutral summed over a set, run_coding.sh's dry run and refusals, and
uL_neutral in the s conversion. The spectrum itself is dadi's call; the one test
that needs dadi is skipped where it is not installed.
"""
import gzip
import importlib.util
import math
import os
import pathlib
import subprocess

import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
RUN = ROOT / "scripts" / "coding" / "run_coding.sh"


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


coding = _load("coding", ROOT / "scripts" / "coding" / "coding.py")
scale_s = _load("scale_s_c", ROOT / "scripts" / "summary" / "scale_s.py")

HEAD = "set\tgene_name\tchrom\tgene_start\tgene_end"


def genes_file(tmp_path, body, head=HEAD + "\tuL_syn\tuL_nonsyn", name="genes.tsv"):
    p = tmp_path / name
    p.write_text(head + "\n" + body)
    return p


def cds_ul(cds, mu=1e-8, r=2.31):
    """DFE_2612's rule: L_syn = CDS/(1+r), L_nonsyn = r*CDS/(1+r)."""
    return mu * cds / (1 + r), mu * r * cds / (1 + r)


# ------------------------------------------------------------- gene table --

def test_read_genes_and_ratio_from_ul(tmp_path):
    a, b = cds_ul(1500), cds_ul(3000)
    p = genes_file(tmp_path,
                   "S1\tG1\tchr1\t100\t200\t%r\t%r\n" % a +
                   "S1\tG2\tchr2\t50\t80\t%r\t%r\n" % b +
                   "S2\tG1\tchr1\t100\t200\t%r\t%r\n" % a)
    rows, has_ul = coding.read_genes(str(p))
    assert has_ul and len(rows) == 3
    inp, ul = coding.table_rows(rows, has_ul, ["S1", "S2"], "/o/coding", "f1", None)
    assert [r["name"] for r in inp] == ["S1", "S2"]
    assert float(inp[0]["ratio"]) == pytest.approx(2.31)
    assert inp[0]["neutral_fs"] == "/o/coding/S1/f1/neutral.fs"
    assert inp[0]["selected_fs"] == "/o/coding/S1/f1/selected.fs"
    assert float(ul[0]["uL_neutral"]) == pytest.approx(a[0] + b[0])
    assert float(ul[1]["uL_neutral"]) == pytest.approx(a[0])


def test_extra_gene_table_columns_are_allowed(tmp_path):
    p = genes_file(tmp_path, "S1\tG1\tchr1\t100\t200\tg1\t1500\n",
                   head=HEAD + "\tgene_id\tcds_len")
    rows, has_ul = coding.read_genes(str(p))
    out = tmp_path / "o"
    assert coding.main(["regions", "--genes", str(p), "--set", "S1",
                        "--out-dir", str(out)]) == 0
    assert (out / "genes.tsv").read_text().splitlines()[0] == HEAD


def test_ratio_from_coding_ratio_without_ul(tmp_path):
    p = genes_file(tmp_path, "S1\tG1\tchr1\t100\t200\n", head=HEAD)
    rows, has_ul = coding.read_genes(str(p))
    assert not has_ul
    inp, ul = coding.table_rows(rows, has_ul, ["S1"], "/o", "f1", 2.31)
    assert inp[0]["ratio"] == "2.31" and ul == []
    with pytest.raises(ValueError, match="CODING_RATIO"):
        coding.table_rows(rows, has_ul, ["S1"], "/o", "f1", None)


@pytest.mark.parametrize("head,body,msg", [
    ("set\tgene_name\tchrom\tgene_start", "S1\tG\tchr1\t1\n", "no column"),
    (HEAD + "\tuL_syn", "S1\tG\tchr1\t1\t5\t1e-8\n", "both or neither"),
    (HEAD, "S1\tG\tchr1\t0\t5\n", "1-based"),
    (HEAD, "S1\tG\tchr1\t9\t5\n", "1-based"),
    (HEAD, "S 1\tG\tchr1\t1\t5\n", "space"),
    (HEAD + "\tuL_syn\tuL_nonsyn", "S1\tG\tchr1\t1\t5\tx\t1\n", "uL_syn"),
])
def test_read_genes_refuses(tmp_path, head, body, msg):
    with pytest.raises(ValueError, match=msg):
        coding.read_genes(str(genes_file(tmp_path, body, head=head)))


def test_a_gene_listed_twice_in_a_set_is_refused(tmp_path):
    p = genes_file(tmp_path, "S1\tG\tchr1\t1\t5\nS1\tG\tchr1\t1\t5\n", head=HEAD)
    rows, _ = coding.read_genes(str(p))
    with pytest.raises(ValueError, match="twice"):
        coding.genes_of(rows, "S1")


# ---------------------------------------------------------------- regions --

def test_merged_regions_are_bed_and_merge_overlaps():
    genes = [dict(chrom="chr1", gene_start=100, gene_end=200),
             dict(chrom="chr1", gene_start=150, gene_end=300),   # overlaps
             dict(chrom="chr1", gene_start=301, gene_end=310),   # adjacent
             dict(chrom="chr1", gene_start=400, gene_end=410),
             dict(chrom="chr2", gene_start=1, gene_end=1)]
    assert coding.merged_regions(genes) == [
        ("chr1", 99, 310), ("chr1", 399, 410), ("chr2", 0, 1)]


def test_region_edges_are_1_based_closed():
    reg = coding.Regions(coding.merged_regions(
        [dict(chrom="chr1", gene_start=100, gene_end=200)]))
    assert ("chr1", 100) in reg and ("chr1", 200) in reg
    assert ("chr1", 99) not in reg and ("chr1", 201) not in reg
    assert ("chr2", 150) not in reg


# ----------------------------------------------------------------- subset --

VCF_HEAD = ("##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n")


def vcf_file(tmp_path, records, name="in.vcf.gz"):
    p = tmp_path / name
    with gzip.open(p, "wt") as fh:
        fh.write(VCF_HEAD)
        for chrom, pos, ref, alt in records:
            fh.write("%s\t%d\t.\t%s\t%s\t.\tPASS\t.\tGT\t0|1\t0|0\n"
                     % (chrom, pos, ref, alt))
    return p


def test_subset_keeps_biallelic_snps_inside_once(tmp_path):
    vcf = vcf_file(tmp_path, [("chr1", 99, "A", "G"),      # outside
                              ("chr1", 100, "A", "G"),     # edge, in
                              ("chr1", 160, "C", "T"),     # in two genes: once
                              ("chr1", 170, "C", "T,G"),   # multiallelic
                              ("chr1", 180, "CA", "C"),    # indel
                              ("chr1", 200, "g", "a"),     # edge, soft-masked
                              ("chr1", 201, "A", "G")])    # outside
    regs = coding.merged_regions([dict(chrom="chr1", gene_start=100, gene_end=170),
                                  dict(chrom="chr1", gene_start=150, gene_end=200)])
    out = tmp_path / "sub.vcf.gz"
    st = coding.subset_vcf(str(vcf), regs, str(out))
    assert st == {"in_regions": 5, "kept": 3, "dropped_not_snp": 2}
    with gzip.open(out, "rt") as fh:
        lines = fh.read().splitlines()
    assert lines[:2] == VCF_HEAD.splitlines()
    assert [int(l.split("\t")[1]) for l in lines[2:]] == [100, 160, 200]


# ------------------------------------------------------------ run_coding --

def run_coding(tmp_path, sets, **extra):
    nonsyn = vcf_file(tmp_path, [("chr1", 150, "A", "G")], "nonsyn.vcf.gz")
    syn = vcf_file(tmp_path, [("chr1", 160, "C", "T")], "syn.vcf.gz")
    pop = tmp_path / "pop.txt"
    pop.write_text("s1\tAFR\ns2\tAFR\n")
    a = cds_ul(1500)
    genes = genes_file(tmp_path, "S1\tG1\tchr1\t100\t200\t%r\t%r\n" % a)
    env = dict(os.environ, OUT=str(tmp_path / "out"), FS_RUN="f1",
               PROJECTION="4", CODING_GENES=str(genes),
               CODING_NONSYN_VCF=str(nonsyn), CODING_SYN_VCF=str(syn),
               POPFILE=str(pop), POP="AFR", DRY_RUN="1", REFS_DIR=str(tmp_path))
    env.pop("CODING_RATIO", None)
    env.update(extra)
    return subprocess.run(["bash", str(RUN)] + list(sets), capture_output=True,
                          text=True, env=env)


def test_run_coding_dry_run_writes_genes_and_regions(tmp_path):
    r = run_coding(tmp_path, ["S1"])
    assert r.returncode == 0, r.stderr
    d = tmp_path / "out" / "coding" / "S1" / "f1"
    assert (d / "regions.bed").read_text() == "chr1\t99\t200\n"
    assert "G1" in (d / "genes.tsv").read_text()
    assert not (d / "selected.fs").exists()
    assert not list((tmp_path / "out" / "coding").glob("input_table.*"))


@pytest.mark.parametrize("extra,msg", [
    (dict(POP="EUR"), "POP='EUR'"),
    (dict(CODING_SYN_VCF="/no/such.vcf.gz"), "missing or empty"),
])
def test_run_coding_refuses_bad_inputs(tmp_path, extra, msg):
    r = run_coding(tmp_path, ["S1"], **extra)
    assert r.returncode != 0 and msg in r.stderr


def test_run_coding_needs_a_ratio_without_ul(tmp_path):
    genes = genes_file(tmp_path, "S1\tG1\tchr1\t100\t200\n", head=HEAD,
                       name="genes_noul.tsv")
    r = run_coding(tmp_path, ["S1"], CODING_GENES=str(genes))
    assert r.returncode != 0 and "CODING_RATIO" in r.stderr
    r = run_coding(tmp_path, ["S1"], CODING_GENES=str(genes), CODING_RATIO="2.31")
    assert r.returncode == 0, r.stderr


def test_run_coding_refuses_an_unknown_set(tmp_path):
    r = run_coding(tmp_path, ["nope"])
    assert r.returncode != 0 and "not in" in r.stderr


def test_run_coding_refuses_finished_spectra(tmp_path):
    d = tmp_path / "out" / "coding" / "S1" / "f1"
    d.mkdir(parents=True)
    (d / "selected.fs").write_text("x\n")
    r = run_coding(tmp_path, ["S1"])
    assert r.returncode != 0 and "FORCE=1" in r.stderr
    assert run_coding(tmp_path, ["S1"], FORCE="1").returncode == 0


# ----------------------------------------------------------- uL_neutral --

def test_scale_s_uL_neutral_equals_mu_times_L():
    sumdfe = [{"outputbase": "S1", "gamma_shape": "0.2", "gamma_scale": "800",
               "ll_gamma": "-100"}]
    edges = [0, 1e-5, 1e-4, 1e-3, 1e-2, 0.5, math.inf]
    a, _ = scale_s.rows_for(sumdfe, {"S1": 4000.0},
                            [{"name": "S1", "mu": "1e-8", "L_neutral": "5e6"}], edges)
    b, _ = scale_s.rows_for(sumdfe, {"S1": 4000.0},
                            [{"name": "S1", "uL_neutral": "0.05"}], edges)
    assert a[0]["Na"] == pytest.approx(b[0]["Na"]) == pytest.approx(4000 / (4 * 0.05))
    assert a[0]["scale_s"] == pytest.approx(b[0]["scale_s"])
    assert b[0]["mu"] == "NA" and b[0]["L_neutral"] == "NA"


# ----------------------------------------------------------- with dadi ----

def test_fs_is_folded_and_projected_as_dadi_does(tmp_path):
    dadi = pytest.importorskip("dadi")
    pop = tmp_path / "pop.txt"
    pop.write_text("s1\tAFR\ns2\tAFR\n")
    vcf = vcf_file(tmp_path, [("chr1", 100, "A", "G"), ("chr1", 101, "C", "T")])
    out = tmp_path / "x.fs"
    coding.build_fs(str(vcf), str(pop), "AFR", 4, str(out))
    fs = dadi.Spectrum.from_file(str(out))
    assert fs.folded and fs.sample_sizes[0] == 4
    assert fs.S() == pytest.approx(2.0)          # both sites: 1 of 4 alleles
