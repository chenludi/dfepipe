"""INPUT_MODE=sfs: spectra made outside the pipeline, DFE in gamma, s afterwards.

What is tested here without dadi or a cluster:
  * the resolver gives bed mode the exact historical file names, so the
    published route is untouched, and gives sfs mode its own
  * check_input.py's verdicts
  * run_input.sh end to end: copy, record, refuse a changed input
  * the chain's order in sfs mode, and that the demo stage gates on the input check
  * scale_s.py turns the published ELS gamma fit back into the published |s|
    bins and Na, given the control mu*L - the conversion is the same arithmetic
    run_bestdfe.sh does in a bed run
"""
import csv
import importlib.util
import os
import pathlib
import re
import subprocess

import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
INPUTS_SH = ROOT / "scripts" / "input" / "inputs.sh"
RUN_INPUT = ROOT / "scripts" / "input" / "run_input.sh"
CHAIN = ROOT / "scripts" / "chains" / "run_all.sh"
EXPECTED = ROOT / "examples" / "encode_els" / "expected"


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


check_input = _load("check_input", ROOT / "scripts" / "checks" / "check_input.py")
scale_s = _load("scale_s", ROOT / "scripts" / "summary" / "scale_s.py")

FOLDED = '5 folded "AFR"\n0 600 300 0 0\n1 0 0 1 1\n'


def resolve(mode, arg, tmp_path):
    script = ('source "%s"; dfepipe_inputs "%s"; '
              'printf "%%s\\n" "$IN_BASE" "$IN_LABEL" "$IN_NEU_FS" "$IN_SEL_FS" '
              '"$IN_NEU_MUT" "$IN_SEL_MUT" "$IN_RATIO"' % (INPUTS_SH, arg))
    env = dict(os.environ, OUT=str(tmp_path), FS_RUN="f1", CTRL_TAG="qui2",
               INPUT_MODE=mode)
    r = subprocess.run(["bash", "-c", script], capture_output=True, text=True,
                       env=env)
    assert r.returncode == 0, r.stderr
    return r.stdout.split("\n")[:7]


# ------------------------------------------------------------------ resolver --

def test_bed_mode_names_are_the_historical_ones(tmp_path):
    base, label, neu, sel, neu_mut, sel_mut, ratio = resolve(
        "bed", "/x/GRCh38-ELS.bed", tmp_path)
    d = "%s/sfs/GRCh38-ELS/f1" % tmp_path
    assert base == "GRCh38-ELS"
    assert label == "exHET_noq.GRCh38-ELS_qui2.chrs_1t22"
    assert neu == d + "/quiecent_ctrl.exHET_noq.GRCh38-ELS_qui2.chrs_1t22.fs"
    assert sel == d + "/has_qui.exHET_noq.GRCh38-ELS_qui2.chrs_1t22.fs"
    assert neu_mut == d + "/fsmut.quiecent_ctrl.exHET_noq.GRCh38-ELS_qui2.chrs_1t22.tab"
    assert sel_mut == d + "/fsmut.has_qui.exHET_noq.GRCh38-ELS_qui2.chrs_1t22.tab"
    assert ratio == ""


def test_bed_mode_keeps_the_double_nc_quirk(tmp_path):
    """run_concat.sh drops `s.nc_` then the first `nc_`, so a bed whose name
    contains nc_ loses it. The resolver must reproduce that, not fix it."""
    _, label, *_ = resolve("bed", "nc_enh.bed", tmp_path)
    assert label == "exHET_noq.enh_qui2.chrs_1t22"


def test_sfs_mode_reads_the_recorded_ratio(tmp_path):
    d = tmp_path / "input" / "AFR_nonSD" / "f1"
    d.mkdir(parents=True)
    (d / "inputs.txt").write_text("name\tAFR_nonSD\nratio\t2.31\n")
    base, label, neu, sel, neu_mut, sel_mut, ratio = resolve(
        "sfs", "AFR_nonSD", tmp_path)
    assert (base, label) == ("AFR_nonSD", "AFR_nonSD")
    assert neu == str(d / "neutral.fs") and sel == str(d / "selected.fs")
    assert neu_mut == "" and sel_mut == ""
    assert ratio == "2.31"


# --------------------------------------------------------------- check_input --

def write_dataset(d, neutral=FOLDED, selected=FOLDED, ratio="2.3"):
    d.mkdir(parents=True, exist_ok=True)
    (d / "neutral.fs").write_text(neutral)
    (d / "selected.fs").write_text(selected)
    (d / "inputs.txt").write_text("name\tx\nratio\t%s\n" % ratio)


def test_read_fs_parses_dadi_format(tmp_path):
    p = tmp_path / "a.fs"
    p.write_text("# a comment\n" + FOLDED)
    dims, folded, data, mask = check_input.read_fs(str(p))
    assert dims == [5] and folded
    assert check_input.segregating(data, mask) == 900


def test_good_dataset_passes(tmp_path):
    write_dataset(tmp_path / "x")
    row = check_input.check_dataset("x", str(tmp_path / "x"), 4, 100)
    assert row["status"] == "PASS", row["reason"]
    assert row["n_neutral"] == 4 and row["snps_selected"] == "900"


@pytest.mark.parametrize("kw, projection, min_snps, needle", [
    ({"selected": "5 unfolded\n0 600 300 10 0\n1 0 0 0 1\n"}, 4, 100, "unfolded"),
    ({"selected": "5\n0 600 300 10 0\n"}, 4, 100, "unfolded"),
    ({}, 160, 100, "PROJECTION"),
    ({}, 4, 5000, "MIN_SNPS"),
    ({"ratio": "-1"}, 4, 100, "positive"),
    ({"ratio": "two"}, 4, 100, "positive"),
    ({"selected": '7 folded\n0 600 300 1 0 0 0\n1 0 0 0 1 1 1\n'}, 4, 100,
     "sample sizes differ"),
])
def test_bad_dataset_fails(tmp_path, kw, projection, min_snps, needle):
    write_dataset(tmp_path / "x", **kw)
    row = check_input.check_dataset("x", str(tmp_path / "x"), projection, min_snps)
    assert row["status"] == "FAIL"
    assert needle in row["reason"]


def test_far_off_ratio_warns(tmp_path):
    write_dataset(tmp_path / "x", ratio="40")
    row = check_input.check_dataset("x", str(tmp_path / "x"), 4, 100)
    assert row["status"] == "WARN" and "lengths" in row["reason"]


# ----------------------------------------------------------------- run_input --

def run_input(tmp_path, table, names, **extra):
    env = dict(os.environ, OUT=str(tmp_path / "out"), INPUT_MODE="sfs",
               INPUT_TABLE=str(table), FS_RUN="f1", PROJECTION="4",
               MIN_SNPS="100")
    env.update(extra)
    return subprocess.run(["bash", str(RUN_INPUT)] + list(names),
                          capture_output=True, text=True, env=env)


def test_run_input_copies_records_and_refuses_a_change(tmp_path):
    syn, mis = tmp_path / "syn.fs", tmp_path / "mis.fs"
    syn.write_text(FOLDED)
    mis.write_text(FOLDED)
    table = tmp_path / "in.tsv"
    table.write_text("name\tneutral_fs\tselected_fs\tratio\tnote\n"
                     "d1\t%s\t%s\t2.3\ta note\n" % (syn, mis))

    r = run_input(tmp_path, table, ["d1"])
    assert r.returncode == 0, r.stderr
    d = tmp_path / "out" / "input" / "d1" / "f1"
    assert (d / "neutral.fs").read_text() == FOLDED
    info = dict(l.split("\t", 1) for l in (d / "inputs.txt").read_text().splitlines())
    assert info["ratio"] == "2.3" and info["neutral_source"] == str(syn)
    assert info["note"] == "a note"
    check = (tmp_path / "out" / "input" / "check_input.f1.tsv").read_text()
    assert "\nd1\tPASS" in check

    r = run_input(tmp_path, table, ["d1"])
    assert r.returncode == 0 and "identical" in r.stdout

    syn.write_text(FOLDED.replace("600", "601"))
    r = run_input(tmp_path, table, ["d1"])
    assert r.returncode != 0 and "different inputs" in r.stderr
    assert (d / "neutral.fs").read_text() == FOLDED      # left alone
    # and the gate file says FAIL, so demo does not run on the old copy
    check = (tmp_path / "out" / "input" / "check_input.f1.tsv").read_text()
    assert "\nd1\tFAIL" in check and "refused" in check

    r = run_input(tmp_path, table, ["d1"], FORCE="1")
    assert r.returncode == 0
    assert "601" in (d / "neutral.fs").read_text()


def test_run_input_refuses_a_relative_path(tmp_path):
    table = tmp_path / "in.tsv"
    table.write_text("name\tneutral_fs\tselected_fs\tratio\n"
                     "d1\tsyn.fs\t/x/mis.fs\t2.3\n")
    r = run_input(tmp_path, table, ["d1"])
    assert r.returncode != 0 and "absolute path" in r.stderr


def test_run_input_missing_spectrum_fails_the_gate(tmp_path):
    table = tmp_path / "in.tsv"
    table.write_text("name\tneutral_fs\tselected_fs\tratio\n"
                     "d1\t/no/syn.fs\t/no/mis.fs\t2.3\n")
    r = run_input(tmp_path, table, ["d1"])
    assert r.returncode != 0
    check = (tmp_path / "out" / "input" / "check_input.f1.tsv").read_text()
    assert "\nd1\tFAIL" in check


def test_run_input_rejects_an_unknown_name(tmp_path):
    table = tmp_path / "in.tsv"
    table.write_text("name\tneutral_fs\tselected_fs\tratio\n")
    r = run_input(tmp_path, table, ["nope"])
    assert r.returncode != 0 and "not in" in r.stderr


def test_run_input_refuses_bed_mode(tmp_path):
    r = run_input(tmp_path, tmp_path / "x.tsv", ["d1"], INPUT_MODE="bed",
                  REFS_DIR=str(tmp_path))
    assert r.returncode == 2


# --------------------------------------------------------------------- chain --

def dry(tmp_path, names, **extra):
    table = tmp_path / "in.tsv"
    table.write_text("name\tneutral_fs\tselected_fs\tratio\n"
                     "d1\t/x/syn.fs\t/x/mis.fs\t2.3\n")
    env = dict(os.environ, OUT=str(tmp_path / "out"), INPUT_MODE="sfs",
               INPUT_TABLE=str(table), FS_RUN="f1", DEMO_RUN="d1",
               CACHE_RUN="c1", DFE_RUN="x1",
               SUMMARY_RUN="s1", DRY_RUN="1", DEMO_P0_DIR=str(tmp_path))
    for k in ("PREP_RUN", "REFS_DIR", "CACHE_MARKER", "NA_REF", "UL_TABLE", "UL_REF"):
        env.pop(k, None)
    env.update(extra)
    return subprocess.run(["bash", str(CHAIN)] + list(names),
                          capture_output=True, text=True, env=env)


def test_chain_sfs_stops_without_a_demo_grid(tmp_path):
    r = dry(tmp_path, ["d1"], DEMO_P0_DIR=str(tmp_path / "missing"))
    assert r.returncode != 0 and "DEMO_P0_DIR" in r.stderr
    # FROM=dfe does not need it
    r = dry(tmp_path, ["d1"], DEMO_P0_DIR=str(tmp_path / "missing"), FROM="dfe")
    assert r.returncode == 0, r.stderr


def test_chain_finds_name_by_header(tmp_path):
    table = tmp_path / "in2.tsv"
    table.write_text("ratio\tname\tneutral_fs\tselected_fs\n"
                     "2.3\td1\t/x/syn.fs\t/x/mis.fs\n")
    r = dry(tmp_path, ["d1"], INPUT_TABLE=str(table))
    assert r.returncode == 0, r.stderr
    r = dry(tmp_path, ["2.3"], INPUT_TABLE=str(table))
    assert r.returncode != 0


def order(r):
    return [m.group(1) for line in (r.stdout + r.stderr).splitlines()
            for m in [re.match(r"\s+(\S+)\s+(TERSE=1|qsub )", line)] if m]


def test_chain_phase_1_in_sfs_mode(tmp_path):
    r = dry(tmp_path, ["d1"])
    assert r.returncode == 0, r.stderr
    assert order(r) == ["input", "demo", "bestdemo", "launch:cache"]
    assert "GATE=input submit_demo.sh d1" in r.stderr


def test_chain_refuses_a_name_not_in_the_table(tmp_path):
    r = dry(tmp_path, ["nope"])
    assert r.returncode == 1 and "not a name" in r.stderr


def test_chain_has_no_prep_in_sfs_mode(tmp_path):
    r = dry(tmp_path, ["d1"], FROM="prep")
    assert r.returncode == 2


def test_an_unknown_input_mode_stops_the_config(tmp_path):
    r = dry(tmp_path, ["d1"], INPUT_MODE="vcf")
    assert r.returncode != 0 and "not bed or sfs" in r.stderr


# ------------------------------------------------------------------- scale_s --

def read_one(path, delimiter="\t"):
    with open(path) as fh:
        return next(csv.DictReader(fh, delimiter=delimiter))


def test_scale_s_reproduces_the_published_els_dfe_in_s():
    """The ELS gamma fit, taken as a gamma-unit result, converted back with the
    control mu*L the bed run used, must give the published Na and |s| bins."""
    best = {}
    for line in (EXPECTED / "demo" / "best_inference.txt").read_text().splitlines():
        k, _, v = line.partition(":")
        best[k] = v
    theta = float(best["theta"])
    ul_ctrl = float(best["mutation_ctrl_diploid"]) / 2      # 2*u*L -> u*L
    summ = read_one(EXPECTED / "summary" / "bestpdf_sumdfe.tsv")
    row = {"outputbase": "ELS",
           "gamma_shape": summ["gamma_shape"], "gamma_scale": summ["gamma_scale"],
           "ll_gamma": summ["ll_gamma"]}
    edges = [0.0, 1e-05, 0.0001, 0.001, 0.01, 0.5, float("inf")]
    rows, labels = scale_s.rows_for(
        [row], {"ELS": theta},
        [{"name": "ELS", "mu": "1", "L_neutral": repr(ul_ctrl)}], edges)
    assert len(rows) == 1
    got = rows[0]
    assert got["Na"] == pytest.approx(float(best["Na"]), rel=1e-12)
    assert got["scale_s"] == pytest.approx(float(summ["gamma_scale_div2Na"]),
                                           rel=1e-12)
    published = read_one(EXPECTED / "dfe" /
                         "dfe_exHET_noq.GRCh38-ELS_qui2.chrs_1t22_gamma.csv",
                         delimiter=",")
    for label in labels:
        assert got[label] == pytest.approx(float(published[label]), abs=1e-12)


def test_s_scales_with_mu_times_l_and_the_gamma_fit_does_not_move():
    row = {"outputbase": "x", "gamma_shape": "0.2", "gamma_scale": "1000"}
    edges = [0, 1e-3, float("inf")]
    ul = [{"name": "x", "mu": "1e-8", "L_neutral": "1e6"},
          {"name": "x", "mu": "2e-8", "L_neutral": "1e6"},
          {"name": "x", "mu": "1e-8", "L_neutral": "2e6"}]
    rows, _ = scale_s.rows_for([row], {"x": 400.0}, ul, edges)
    a, b, c = rows
    assert a["Na"] == pytest.approx(400 / (4 * 1e-8 * 1e6))
    assert b["Na"] == pytest.approx(a["Na"] / 2) == pytest.approx(c["Na"])
    assert b["scale_s"] == pytest.approx(2 * a["scale_s"])
    assert {r["scale_gamma"] for r in rows} == {1000.0}


def test_neugamma_puts_pneu_in_the_first_s_bin():
    row = {"outputbase": "x", "neugamma_shape": "0.2", "neugamma_scale": "1000",
           "neugamma_pneu": "0.3"}
    rows, labels = scale_s.rows_for(
        [row], {"x": 400.0}, [{"name": "x", "mu": "1e-8", "L_neutral": "1e6"}],
        [0, 1e-3, float("inf")])
    r = rows[0]
    assert r[labels[0]] + r[labels[1]] == pytest.approx(1.0)
    assert r[labels[0]] >= 0.3


# ------------------------------------------------------ gamma range / ref Na --

ref_na = _load("ref_na", ROOT / "scripts" / "input" / "ref_na.py")
RUN_CACHE = ROOT / "scripts" / "cache" / "run_cache.sh"
MARKERS = ROOT / "config" / "cache_markers.tsv"


def test_marker_table_ranges():
    rows = {r["marker"]: r for r in csv.DictReader(open(MARKERS), delimiter="\t")}
    assert "gamma1" not in rows
    a = rows["abs_default"]
    assert (a["gamma_lo"], a["gamma_hi"], a["gamma_pts"], a["grids"]) == \
        ("0.04", "20000", "300", "1500 1520 1540")
    # abs_default is marker 1's |s| range at Na = 20000
    one = rows["1"]
    assert 2 * float(one["gamma_s_low"]) * 20000 == pytest.approx(0.04)
    assert 2 * float(one["gamma_s_high"]) * 20000 == pytest.approx(20000)
    assert one["gamma_pts"] == a["gamma_pts"] and one["grids"] == a["grids"]
    # meixi and large unchanged
    assert (rows["meixi"]["gamma_lo"], rows["meixi"]["gamma_hi"]) == ("0.00001", "10000")
    assert (rows["large"]["gamma_lo"], rows["large"]["gamma_hi"]) == ("1e-7", "10000")


@pytest.mark.parametrize("mode,marker", [("bed", "1"), ("sfs", "abs_default")])
def test_default_marker_per_mode(tmp_path, mode, marker):
    env = dict(os.environ, INPUT_MODE=mode, REFS_DIR=str(tmp_path), OUT=str(tmp_path))
    env.pop("CACHE_MARKER", None)
    r = subprocess.run(["bash", "-c", 'source "$1" && echo "$CACHE_MARKER"', "_",
                        str(ROOT / "config" / "pipeline.conf")],
                       capture_output=True, text=True, env=env)
    assert r.returncode == 0, r.stderr
    assert r.stdout.strip().splitlines()[-1] == marker


def _best(tmp_path, theta=4000.0):
    p = tmp_path / "best_inference.txt"
    p.write_text("max_ll_key:k1\ntheta:%s\nNa:NA\n" % theta)
    return p


def _ul(tmp_path, rows):
    p = tmp_path / "ul.tsv"
    p.write_text("name\tmu\tL_neutral\tlabel\n" +
                 "".join("\t".join(map(str, r)) + "\n" for r in rows))
    return p


def test_ref_na_given_na_wins(tmp_path):
    ul = _ul(tmp_path, [("d1", 1e-8, 1e6, "a")])
    assert ref_na.ref_na("d1", _best(tmp_path), "20000", ul, "a") == (20000.0, "NA_REF")


def test_ref_na_from_ul_table(tmp_path):
    ul = _ul(tmp_path, [("d1", 1e-8, 1e6, "low"), ("d1", 2e-8, 1e6, "high"),
                        ("d2", 1e-8, 5e5, "x")])
    best = _best(tmp_path, theta=4000.0)
    na, src = ref_na.ref_na("d1", best, "", ul, "high")
    assert na == pytest.approx(4000.0 / (4 * 2e-8 * 1e6))
    assert src.endswith("label=high")
    # one row for the name: no label needed
    assert ref_na.ref_na("d2", best, "", ul, "")[0] == pytest.approx(4000.0 / (4 * 1e-8 * 5e5))


@pytest.mark.parametrize("na_ref,ul,label", [
    ("", None, ""),           # nothing given
    ("", "ul", ""),           # two rows for d1, no label
    ("", "ul", "nope"),       # label not there
    ("-5", None, ""),         # bad Na
])
def test_ref_na_refuses(tmp_path, na_ref, ul, label):
    table = _ul(tmp_path, [("d1", 1e-8, 1e6, "low"), ("d1", 2e-8, 1e6, "high")])
    with pytest.raises(ValueError):
        ref_na.ref_na("d1", _best(tmp_path), na_ref, table if ul else "", label)


def _cache_dry(tmp_path, **extra):
    out = tmp_path / "out"
    d = out / "demo" / "d1" / "f1-three_epoch-dm1"
    d.mkdir(parents=True)
    (d / "best_inference.txt").write_text("max_ll_key:k1\ntheta:4000\nNa:NA\n")
    (d / "d1.k1.InferDM.bestfits").write_text("x\n")
    env = dict(os.environ, OUT=str(out), INPUT_MODE="sfs", FS_RUN="f1",
               DEMO_RUN="dm1", DEMO_MODEL="three_epoch", CACHE_RUN="c1",
               DRY_RUN="1")
    for k in ("CACHE_MARKER", "NA_REF", "UL_TABLE", "UL_REF", "REFS_DIR"):
        env.pop(k, None)
    env.update(extra)
    r = subprocess.run(["bash", str(RUN_CACHE), "d1"], capture_output=True,
                       text=True, env=env)
    return r, out / "cache" / "d1"


def _spec(cache_root):
    spec = next(cache_root.glob("*/spec.txt"))
    return dict(l.split("=", 1) for l in spec.read_text().splitlines() if "=" in l)


def test_cache_sfs_default_is_abs_default(tmp_path):
    r, root = _cache_dry(tmp_path)
    assert r.returncode == 0, r.stderr
    s = _spec(root)
    assert (s["CACHE_MARKER"], s["gamma_lo"], s["gamma_hi"], s["gamma_pts"]) == \
        ("abs_default", "0.04", "20000", "300")
    assert s["Na"] == "NA"


def test_cache_sfs_s_marker_with_na_ref(tmp_path):
    r, root = _cache_dry(tmp_path, CACHE_MARKER="1", NA_REF="20000")
    assert r.returncode == 0, r.stderr
    s = _spec(root)
    assert float(s["gamma_lo"]) == pytest.approx(0.04)
    assert float(s["gamma_hi"]) == pytest.approx(20000)
    assert s["Na_source"] == "NA_REF"


def test_cache_sfs_s_marker_from_ul_table(tmp_path):
    ul = _ul(tmp_path, [("d1", 1e-8, 1e6, "ref")])
    r, root = _cache_dry(tmp_path, CACHE_MARKER="1", UL_TABLE=str(ul))
    assert r.returncode == 0, r.stderr
    s = _spec(root)
    na = 4000 / (4 * 1e-8 * 1e6)
    assert float(s["Na"]) == pytest.approx(na)
    assert float(s["gamma_hi"]) == pytest.approx(2 * 0.5 * na)


def test_cache_sfs_s_marker_without_na_stops(tmp_path):
    r, _ = _cache_dry(tmp_path, CACHE_MARKER="1")
    assert r.returncode != 0
    assert "NA_REF" in r.stderr
