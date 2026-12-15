# References

Verbatim quotes from primary sources, for any claim in this package that rests
on one. A document here carries the quote, the source URL and the section it
came from; the pipeline's own files cite it in short form and point here.

The rule is that a number or a method attributed to a paper, a tool's
documentation or a spec is verified against that source and quoted, rather than
paraphrased from memory or from another citation.

Claims in this package that still need a source quoted here:

- `ROULETTE_SCALE = 1.015e-7` (`config/pipeline.conf`), which converts a
  Roulette table value to a per-site diploid rate. Currently cited only to
  `dadi_cal_ll_neu_0723.py:155`, which is where the pipeline got it, not where
  it comes from. Needs the Roulette paper or its documentation.
- the `1e-4` threshold below which `neugamma` treats a selection coefficient as
  neutral (`setup/patches/dadi_DFE_PDFs.patch`). Cited to the patch itself.
- the `three_epoch` model's definition and parameter order, currently taken from
  dadi's own source.
- **Resolved by removal, 2026-10-01:** `check_bed.py` asserted that "hg19
  coordinates fall inside hg38 extents". That was written from recall, with no
  source, and it is not reliably true - the two builds differ in both directions
  by chromosome. The message now states only what the code checks: a coordinate
  more than `BEYOND_MASK_SLACK` past the mask. If a real assembly check is ever
  wanted, it needs per-build chromosome lengths from the assembly reports, quoted
  here.

Quoted here:

- `dadi_gamma.md`: gamma = 2·Nref·s and h = 0.5, from dadi 2.3.3's source. Used
  by the conversion to s in `run_bestdfe.sh` and `scripts/summary/scale_s.py`.
