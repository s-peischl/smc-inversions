# SMC for chromosomal inversions

C++ implementation of the sequential Markovian coalescent (SMC) extended to polymorphic chromosomal inversions, as described in:

> Peischl S, Koch E, Guerrero RF, Kirkpatrick M (2013). **A sequential coalescent algorithm for chromosomal inversions.** *Heredity* 111: 200–209. [doi:10.1038/hdy.2013.38](https://doi.org/10.1038/hdy.2013.38)

The algorithm walks along the chromosome for a sample of two lineages, one carrying the standard (`S`) and one the inverted (`I`) arrangement, and tracks how the pairwise coalescence time changes along the sequence. Recombination between arrangements is restricted to gene flux events (double crossovers / gene conversion) in heterokaryotypes, so lineages can switch karyotypic background only through these events.

This is the original research code (2011–2014), published as is.

## Files

| File | Contents |
|------|----------|
| `main.cpp` | Parameters, the SMC algorithm, and output |
| `Lineages.h`, `lineages.cpp` | `Lineages` class: history of a lineage's karyotypic context (S/I) back in time |
| `rec_events.h`, `rec_events.cpp` | `RecEvents` class: pending gene flux events whose second breakpoint lies further along the sequence |

## Building

Requires a C++ compiler and the [Boost](https://www.boost.org/) headers (random and math; header-only).

```bash
c++ -O2 -I. -I/path/to/boost/include main.cpp lineages.cpp rec_events.cpp -o smcinv
```

The `-I.` flag is needed because the local headers are included with angle brackets. On macOS with Homebrew: `brew install boost`, then use `-I/opt/homebrew/include`.

## Parameters

Parameters are set at the top of `main()` in `main.cpp`:

| Variable | Meaning | Default |
|----------|---------|---------|
| `rho` | population-scaled recombination rate, ρ = 4Nr | 5000 |
| `r_het` | fraction of recombination events in heterokaryotypes that are gene flux events | 0.0002 |
| `d_r_length` | size of gene flux tracts | 0.3 |
| `n_runs` | number of replicates | 100 |

Positions along the chromosome are scaled to [0, 1]. The rate at which gene flux tracts cover a site, min(L, x, 1 − x)/(1 − L) for tract length L = `d_r_length`, assumes L ≤ 0.5.

By default lineage 1 carries the standard and lineage 2 the inverted arrangement; commented-out lines in `main.cpp` assign arrangements at random instead.

## Output

Results are appended to `output.txt` in the working directory. Each line is one replicate and holds the pairwise coalescence time at positions 0.005, 0.010, …, 0.995 along the chromosome, separated by spaces.

## Citation

If you use this code, please cite the paper above.

## Extension to *n* samples (2026, not part of the paper)

The folder [`extension-nsample/`](extension-nsample/) contains a new, separate implementation that extends this algorithm to samples of any number of standard and inverted chromosomes. It is early-stage and not yet thoroughly tested; see [`extension-nsample/README.md`](extension-nsample/README.md). It is an extension of the 2013 paper, not the code used for it. The original program above is unchanged.
