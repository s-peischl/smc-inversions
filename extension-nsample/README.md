# Extension: SMC with an inversion for *n* samples

> **This folder is an extension of, not part of, the published work.**
> The code in the parent directory is the original program of
> Peischl S, Koch E, Guerrero RF, Kirkpatrick M (2013). A sequential coalescent
> algorithm for chromosomal inversions. *Heredity* 111: 200–209.
> [doi:10.1038/hdy.2013.38](https://doi.org/10.1038/hdy.2013.38).
> It handles two lineages and is left unchanged.
>
> `extension-nsample/` (2026) is a new implementation of the same algorithm
> for any number of standard and inverted chromosomes. It adds two
> corrections found while validating against exact theory: flux tracts that
> start inside the region, and SMC′ re-attachment. Results from this folder
> are **not** in the 2013 paper and have not been peer reviewed.
>
> **Status: early-stage, not yet thoroughly tested.** The simulator has been
> checked against exact single-site and two-locus results for a limited set
> of parameters (`python/validate.py`). Other parameter regions and output
> formats may still contain errors. Use with care.

**Why the two corrections.** (1) The 2013 scheme removes flux events at the
right end of their tract but never adds tracts that start inside the region;
the marginal genealogy then lags behind the flux profile (up to 10% bias in
mean coalescence times at low rho). (2) In the plain SMC a recombining lineage
may not re-join its own branch. With an inversion a lineage is often alone in
its arrangement, so the true process re-coalesces it with itself almost at
once; the SMC instead re-randomises its history and underestimates the
correlation along the inversion by 2-4x. SMC′ re-attachment fixes this.

## Build and run

```bash
make
./smcinv --help
```

No dependencies (C++17, standard library only).

Example: 10 standard and 10 inverted chromosomes, inversion at frequency 0.3,
gene-conversion tracts with a mean length of 1% of the inversion, ms-style
haplotypes:

```bash
./smcinv --nS 10 --nI 10 --p 0.3 --rho 2000 --c 0.01 --tract gc:0.01 --out ms --theta 100 --reps 10
```

## Parameters (time in units of 2N generations, as in the paper)

| flag | meaning | default |
|---|---|---|
| `--nS`, `--nI` | sample sizes of standard and inverted chromosomes | 1, 1 |
| `--p` | frequency of the inverted arrangement, constant in time | 0.5 |
| `--traj FILE` | frequency trajectory p(t) instead of `--p` (see below) | – |
| `--age T` | origin of the inversion at time T before sampling | none |
| `--founder` | `single`: one mutation, I lineages coalesce at the origin; `many`: introduced on many chromosomes at once, I lineages become S at the origin | `single` |
| `--tunit G` | divide trajectory times and `--age` by G (e.g. G = 2N for times in generations) | 1 |
| `--rho` | 4Nr of the inverted region in homokaryotypes | 10000 |
| `--c` | gene-flux coefficient (flux rate in heterokaryotypes / rho) | 2e-4 |
| `--tract` | `fixed:L` (double crossover, length L, as in 2013 code), `dco` (two uniform crossover points, phi = 2x(1-x)), `gc:L` (gene conversion, mean length L) | `fixed:0.3` |
| `--x0`, `--x1` | simulated interval inside (0,1) | 1e-4, 0.9999 |
| `--left 0/1` | include flux tracts that start inside the region | 1 |
| `--smcp 0/1` | SMC' (1) or SMC (0) re-attachment | 1 |
| `--out` | `grid`, `trees`, `ms`, `segs` | `grid` |
| `--theta` | 4Nμ for the whole region (for `--out ms`) | – |
| `--reps`, `--seed`, `--grid` | replicates, RNG seed, grid spacing | 100, 1, 0.005 |

**Frequency trajectories.** `--traj FILE` takes lines `t p` (whitespace
separated, `#` for comments): t is time back from sampling, increasing and
starting at 0; p(t) is piecewise constant, p(t) = p_k for t_k ≤ t < t_{k+1},
and the last value extends backwards in time. An optional last line `t 0`
marks the origin of the inversion (equivalently, use `--age`). All
rates (coalescence 1/p, 1/(1-p); flux; homokaryotypic recombination) follow
p(t); the trajectory is given and fixed, as in structured-coalescent
simulations of sweeps (mssel, msms). Forward-time trajectories, e.g. from
SLiM, have to be reversed and rescaled first. With `--founder single`, I
lineages that have not coalesced by the origin coalesce just below it (a
trajectory that ends near p = 1/2N makes this rare); with `--founder many` (an
inversion started at a given frequency on many chromosomes, as in SLiM runs)
they all become standard at the origin. Example, inversion at 0.25 for 2.5
time units after being introduced at that frequency:

```bash
./smcinv --nS 10 --nI 10 --p 0.25 --age 2.5 --founder many --rho 2000 --c 0.01 --tract dco --out ms --theta 100
```

Output formats:
- `grid`: one row per replicate and grid point x: mean pairwise coalescence
  times within S, within I and between arrangements, TMRCA, total tree
  length, and whether the S and I samples are each monophyletic.
- `trees`: `x_from x_to newick` per tree segment. Leaves are `S1..`, `I1..`.
- `ms`: ms-like output (positions in (0,1), haplotypes; the first nS rows are
  standard chromosomes).
- `segs`: `x_from x_to TMRCA L` per segment.

**Mapping to the original program** (which fixes p = 1/2):
`--rho` = 2 × `rho`, `--c` = `r_het`, `--tract fixed:d_r_length`. To reproduce
the 2013 algorithm exactly, use `--left 0 --smcp 0`. The new defaults
(`--left 1 --smcp 1`) are more accurate (see above).

## Files

- `src/smcinv.cpp`: the simulator.
- `python/theory.py`: exact single-site results for n samples, exact
  two-locus ARG moments for a pair, and approximations.
- `python/validate.py`: checks against the original program and the theory
  (`python3 validate.py [path/to/original/binary]`).
- `python/validate_traj.py`: checks runs with a trajectory or an age against
  the exact two-lineage chain at each grid point.
- `python/figures.py`, `python/fst_noise.py`, `python/fst_noise_fig.py`,
  `python/pattern_figs.py`: figures and checks of the windowed F_ST analyses.
  Run from `python/` after `make`; output goes to `results/` (created on
  demand, not part of the repository). Needs numpy and matplotlib.
