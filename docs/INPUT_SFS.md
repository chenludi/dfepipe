# Starting from your own spectra: INPUT_MODE=sfs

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
export INPUT_MODE=sfs INPUT_TABLE=/path/to/inputs.tsv CACHE_MARKER=gamma1
export FS_RUN=in_261215 DEMO_RUN=demo_261215 CACHE_RUN=cache_261215 \
       DFE_RUN=dfe_261215 SUMMARY_RUN=sum_261215

DRY_RUN=1 bash scripts/chains/run_all.sh AFR_nonSD AFR_dup    # always, first
bash scripts/chains/run_all.sh AFR_nonSD AFR_dup
```

The arguments are dataset names from the table. `PREP_RUN` and `REFS_DIR` are
not needed. The chain is

```
input     one job     copy each row's spectra in, record them, check them
demo      array       the demographic fits to neutral.fs
bestdemo  one job     the winning demography
cache     array       expected spectra over gamma, absolute bounds
fitneu / dfe / bestdfe / summary / bestpdf    as in a bed run
```

and `FROM` takes `input demo cache dfe summary`.

## What comes out, and in what units

The DFE is reported in **gamma = 2·Na·s**, with Na the reference size of the
fitted demographic model and s the heterozygote's selection coefficient (dadi's
convention: `docs/references/dadi_gamma.md`). Concretely:

- the cache uses a marker with absolute gamma bounds. `CACHE_MARKER=gamma1`
  (`config/cache_markers.tsv`) spans |gamma| 1e-4 to 50000, which contains
  |s| = 0.5 for any Na up to 50000. A marker that scales its bounds by Na is
  refused in this mode, because there is no Na
- the starting-point grid keeps combinations whose mean shape·scale lies inside
  the cache's own |gamma| span, read from the cache, where a bed run uses
  2e-6·Na to Na
- `best_inference.txt` carries `Na:NA`; `large_ll.txt` keeps its columns, with
  `scale_div2Na`, `sdadi` and `Ne` as NA
- the discretised DFE uses `DFE_BINS_GAMMA` (|gamma|), labelled `|gamma|`
- `sumdfe.tsv` has one row per dataset, `outputbase` = the name, `u`, `l`,
  `ul` as NA, and an extra `ratio` column

## The DFE in s: afterwards, for any μ·L, without refitting

The fit sees only the ratio, so its shape, its scale in gamma and pneu do not
depend on the absolute μ·L. That enters only through Na:

    Na      = θ_neutral / (4 · μ · L_neutral)
    scale_s = scale_gamma / (2 · Na)

so s is proportional to μ·L_neutral. `scripts/summary/run_scale_s.sh` applies
this to a finished run:

```bash
bash scripts/summary/run_scale_s.sh mu_range.tsv
```

with `mu_range.tsv` tab-separated, `name  mu  L_neutral  [label]`, as many rows
per dataset as values to try. It writes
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
