# dadi: gamma = 2·Nref·s, and h = 0.5

Source: dadi 2.3.3, the version this package pins, vendored as
`setup/vendor/dadi-2.3.3.tar.gz` (upstream https://bitbucket.org/gutenkunstlab/dadi).
Quoted from the source files inside that tarball.

## gamma and the dominance convention

`dadi/PhiManip.py`, docstring of `phi_1D`, lines 20-24:

> gamma: scaled selection coefficient, equal to 2*Nref * s, where s is the
>        selective advantage.
> h: Dominance coefficient. If A is the selected allele, the aa has fitness 1,
>    aA has fitness 1+2sh and AA has fitness 1+2s. h = 0.5 corresonds to
>    genic selection.

## h is 0.5 in the selection models the cache uses

`dadi/PhiManip.py`, line 11:

> def phi_1D(xx, nu=1.0, theta0=1.0, gamma=0, h=0.5, theta=None, beta=1):

`dadi/Integration.py`, line 176:

> def one_pop(phi, xx, T, nu=1, gamma=0, h=0.5, theta0=1.0, initial_t=0,

`dadi/DFE/DemogSelModels.py`, `three_epoch_sel`, lines 299-304, which passes no h:

>     nuB,nuF,TB,TF,gamma = params
>
>     xx = Numerics.default_grid(pts)
>     phi = PhiManip.phi_1D(xx, gamma=gamma)
>
>     phi = Integration.one_pop(phi, xx, TB, nuB, gamma=gamma)

## What this package uses it for

- `scripts/dfe/run_bestdfe.sh` (bed mode) and `scripts/summary/scale_s.py`
  (INPUT_MODE=sfs) both turn a fitted gamma-distribution scale into units of s
  by dividing by 2·Na, where Na is the demographic model's reference size.
- With h = 0.5 the heterozygote has fitness 1+s, so the reported s is the
  heterozygote's selection coefficient.
