# Coding front end: a gene set to an sfs-mode run

`scripts/coding/run_coding.sh` turns gene sets plus one VCF per variant class
into the spectra and the input table that `INPUT_MODE=sfs` starts from
(`docs/INPUT_SFS.md`). It only sums what it is given: which genes form a set,
how variants were classified (e.g. by VEP) and what the mutational targets are
all belong to the caller.

## What you supply

| variable | what |
|---|---|
| `CODING_GENES` | gene table, below |
| `CODING_NONSYN_VCF` | variants of the selected class (e.g. missense), all genes |
| `CODING_SYN_VCF` | variants of the neutral class (e.g. synonymous), all genes |
| `POPFILE`, `POP` | dadi's sample → population panel and the population, as in a bed run |
| `CODING_RATIO` | only when the gene table has no uL columns |

The spectra are projected to `PROJECTION` haplotypes, as in a bed run.

The gene table is tab-separated with a header, one row per gene and set:

| column | what |
|---|---|
| `set` | the gene set; it becomes the dataset name |
| `gene_name`, `chrom`, `gene_start`, `gene_end` | 1-based, closed coordinates |
| `uL_syn`, `uL_nonsyn` | optional: the gene's mutational target for each class, per haploid genome per generation (μ·L for a constant rate, Σμ_i for per-site rates) |

A gene may be in several sets, one row per set.

## What it does, per set

1. Writes the set's genes (`genes.tsv`) and their coordinates, merged where
   genes overlap (`regions.bed`), so no variant is counted twice.
2. Subsets each VCF to those regions, keeping biallelic SNPs only, into a
   scratch directory that is removed afterwards.
3. Builds the folded spectrum projected to `PROJECTION` with the bed route's own
   call (`scripts/sfs/run_sfs_chrom.sh`): `dadi.Misc.make_data_dict_vcf`, then
   `dadi.Spectrum.from_data_dict(projections=[PROJECTION], polarized=False)`.
   Sites called in fewer than `PROJECTION` haplotypes are dropped by the
   projection.
4. Records variants in the regions, variants kept and segregating sites after
   projection in `counts.tsv`, and the inputs in `spec.txt`.

Then, for all sets given at once:

- `$OUT/coding/input_table.<FS_RUN>.tsv`: the `INPUT_TABLE`. With uL columns,
  ratio = Σ uL_nonsyn / Σ uL_syn over the set's genes; without them,
  `CODING_RATIO`.
- `$OUT/coding/ul_table.<FS_RUN>.tsv` (uL columns only): `name  uL_neutral`,
  with uL_neutral = Σ uL_syn. Give it as `UL_TABLE` and
  `scripts/summary/run_scale_s.sh` reports the DFE in s, with
  Na = θ_neutral / (4 · uL_neutral).

## Running it

```bash
source config/profiles/<yoursite>.conf
export FS_RUN=coding_261216 CODING_GENES=/path/genes.tsv \
       CODING_NONSYN_VCF=/path/nonsyn.vcf.gz CODING_SYN_VCF=/path/syn.vcf.gz
DRY_RUN=1 bash scripts/coding/run_coding.sh nonSD VIP     # checks inputs, no dadi
bash scripts/coding/run_coding.sh nonSD VIP
```

It prints the `INPUT_TABLE` (and `UL_TABLE`) to use; then run the sfs-mode
chain with them (`docs/INPUT_SFS.md`). A set that already has spectra under this
`FS_RUN` is refused unless `FORCE=1`: a changed gene set or VCF is a new
`FS_RUN`.

## Not done here

- No sequence is read: the mutational targets come from the gene table or from
  `CODING_RATIO`.
- No annotation: the two VCFs must already hold one class each.
