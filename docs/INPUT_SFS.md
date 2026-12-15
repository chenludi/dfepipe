# Starting from your own spectra: INPUT_MODE=sfs

For coding gene sets, `docs/CODING.md` builds these spectra and the input
table from one VCF per class and a gene table.

The default route (`INPUT_MODE=bed`) builds everything from a noncoding bed:
local neutral controls, their spectra, and the mutational target of each from
Roulette rates. `INPUT_MODE=sfs` skips that and starts from spectra you made
yourself, for example synonymous and missense sites of a gene set. Everything
from the demography onward is the same pipeline: the same starting-point grid,
SGE fan-out, resume, checks and model choice.

## What you supply

A table, `INPUT_TABLE`, tab-separated with a header, one row per dataset:

| column | what |
|---|---|
| `name` | the dataset key; every output directory is named by it |
| `neutral_fs` | folded, one-dimensional dadi spectrum of the neutral class (e.g. synonymous). The demography is fitted to it |
| `selected_fs` | folded, one-dimensional dadi spectrum of the selected class (e.g. missense), same sample size. The DFE is fitted to it |
| `ratio` | θ_selected / θ_neutral = (μ·L)_selected / (μ·L)_neutral |
| `note` | optional free text, kept with the copies |

Both spectra must have sample size `PROJECTION` and at least `MIN_SNPS`
segregating sites. Folded only: the DFE is fitted with `--nomisid`, which
assumes the ancestral allele is never wrong, and a folded spectrum does not
depend on it.

**The ratio** is the selected class's mutational target over the neutral
class's. A single per-site mutation rate μ cancels in it, but the lengths do
not: L_selected and L_neutral are the numbers of sites where a mutation would be
counted in each class (for coding data, the expected number of missense and of
synonymous changes the analysed CDS offers). With a context-dependent rate model
the ratio is Σμ over each class's sites instead.

## Running it

```bash
source config/profiles/<yoursite>.conf
export INPUT_MODE=sfs INPUT_TABLE=/path/to/inputs.tsv     # CACHE_MARKER defaults to abs_default
export FS_RUN=in_261215 DEMO_RUN=demo_261215 CACHE_RUN=cache_261215 \
       DFE_RUN=dfe_261215 SUMMARY_RUN=sum_261215

DRY_RUN=1 bash scripts/chains/run_all.sh AFR_nonSD AFR_dup    # always, first
bash scripts/chains/run_all.sh AFR_nonSD AFR_dup
```

The arguments are dataset names from the table. `PREP_RUN` is not needed.
`REFS_DIR` is needed only for the demo stage's starting-point grid,
`DEMO_P0_DIR` (default `$REFS_DIR/dadi_initialparams/<DEMO_MODEL>_<DEMO_P0_SET>`):
set either one, or the chain stops before submitting anything. Give the spectra
in the input table as absolute paths: the input job copies them from its own
working directory. The chain is

```
input     one job     copy each row's spectra in, record them, check them
demo      array       the demographic fits to neutral.fs
bestdemo  one job     the winning demography
cache     array       expected spectra over gamma (abs_default unless you pick another marker)
fitneu / dfe / bestdfe / summary / bestpdf    as in a bed run
```

and `FROM` takes `input demo cache dfe summary`.

## What comes out, and in what units

The DFE is reported in **gamma = 2·Na·s**, with Na the reference size of the
fitted demographic model and s the heterozygote's selection coefficient (dadi's
convention: `docs/references/dadi_gamma.md`). Concretely:

- the cache's gamma range comes from a marker in `config/cache_markers.tsv`:
  see "Choosing the gamma range" below
- the starting-point grid keeps combinations whose mean shape·scale lies inside
  the cache's own |gamma| span, read from the cache, where a bed run uses
  2e-6·Na to Na
- `best_inference.txt` carries `Na:NA`; `large_ll.txt` keeps its columns, with
  `scale_div2Na`, `sdadi` and `Ne` as NA
- the discretised DFE uses `DFE_BINS_GAMMA` (|gamma|), labelled `|gamma|`
- `sumdfe.tsv` has one row per dataset, `outputbase` = the name, `u`, `l`,
  `ul` as NA, and an extra `ratio` column

## Choosing the gamma range

By default the cache uses absolute gamma bounds, so it needs no Na and does not
depend on μ·L. Pick the marker for the population:

| `CACHE_MARKER` | \|gamma\| range | points | grids | use for |
|---|---|---|---|---|
| `abs_default` (default) | 0.04 – 20000 | 300 | 1500 1520 1540 | human data: marker `1`'s \|s\| 1e-6 – 0.5 at Na = 20000 |
| `meixi` | 1e-5 – 10000 | 901 | 3000 3020 3040 | species with a small effective population size |
| `large` | 1e-7 – 10000 | 1001 | 5000 5020 5040 | more extreme populations |

`meixi` and `large` cost much more cache time (larger grids, more points).

**Option: an |s| range.** `CACHE_MARKER=1` (|s| 1e-6 – 0.5, bounds 2·s·Na) works
in this mode too, given an Na for the bounds:

- `NA_REF=<Na>`, which wins if set, or
- `UL_TABLE=<ul.tsv>` (below), Na = θ_neutral / (4 · uL_neutral) from the row
  for each dataset; `UL_REF=<label>` picks the row when a dataset has several.

Without either the cache stage stops and says so. The Na used and where it came
from are in the cache's `spec.txt` (`Na=`, `Na_source=`). It sets the bounds
only: the DFE is still reported in gamma, and converted to s as below. At
another μ·L the |s| range the cache covers shifts by Na_ref / Na.

## The DFE in s: afterwards, for any μ·L, without refitting

The fit sees only the ratio, so its shape, its scale in gamma and pneu do not
depend on the absolute μ·L. That enters only through Na:

    Na      = θ_neutral / (4 · μ · L_neutral)
    scale_s = scale_gamma / (2 · Na)

so s is proportional to μ·L_neutral. `scripts/summary/run_scale_s.sh` applies
this to a finished run:

```bash
bash scripts/summary/run_scale_s.sh mu_range.tsv     # or set UL_TABLE and give no argument
```

with `mu_range.tsv` tab-separated, `name  uL_neutral  [label]` (uL_neutral =
μ·L_neutral, or Σμ_i for per-site rates, per haploid per generation), or the
older `name  mu  L_neutral  [label]`; as many rows per dataset as values to try. It writes
`$OUT/summary/<SUMMARY_RUN>/scale_s.mu_range.tsv`: per row Na, the scale in s,
the mean |s| of the gamma part, and the DFE binned in `DFE_BINS` (|s|) by the
same rule `run_bestdfe.sh` uses. Converting the published ELS gamma fit back
with the bed run's own control μ·L reproduces its Na and its six |s| bins to
1e-12 (`tests/test_input_sfs.py`).

**What is a rescaling and what is a refit.** Another μ, or another L_neutral
for the same sites, is a rescaling: one `run_scale_s.sh` table. Another
definition of the sites behind either class - a different gene set, a different
CDS filter, a context-dependent rate model in place of a uniform one - changes
the ratio, and that is a new input row under a new `FS_RUN` and a new fit.

## Where things are

```
$OUT/input/<name>/<FS_RUN>/neutral.fs     the copies every later stage reads
                           selected.fs
                           inputs.txt     sources, md5s, ratio, note
$OUT/input/check_input.<FS_RUN>.tsv       what demo gates on
```

The rest is laid out exactly as in a bed run, keyed by the dataset name.
Taking a dataset in again under the same `FS_RUN` is a no-op if the files are
identical and is refused if they differ (`FORCE=1` replaces them): a changed
input is a new `FS_RUN`.

## Not supported in this mode

- unfolded spectra, and so the ancestral-misidentification parameter
- more than one population
- `MODELSEL_SMALL_L`, which compares against a sequence length this mode does
  not have; leave it at 0
