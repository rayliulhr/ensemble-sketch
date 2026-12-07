# What a small display preserves

There are two tests. The FUS condition comparison asks whether a gallery preserves a difference **between** two records. The NMR benchmark asks whether a gallery preserves distances **within** one record. Both tests start from already deposited coordinates. The [source notes](SOURCES.md) describe the panel and its limits.

## What is learned

A model is a deposited set of coordinates. For a pair of Cα positions, one model supplies one distance in angstroms. The complete record supplies an empirical distribution. Let `u` be the normalized reference weights over models, and `w` the proposed sparse display weights. Both sum to one. A single `w` must describe all training pairs in one record.

I minimize the mean integrated squared gap between the two cumulative distribution functions (CDFs). Define `D[i,j]` as the mean absolute difference between the intrachain distances in models i and j across training pairs. The objective is

```text
L(w) = -0.5 (w-u)' D (w-u).
```

This follows by writing each absolute difference as the integral of the squared difference between two threshold indicators. The linear terms vanish because the signed weights sum to zero.

The first model minimizes `D u`. At each step I consider each unused model i. I transfer a fraction of the current mass to it along `w + a (e_i - w)`. The loss is quadratic in a, so I evaluate the minimizer clipped to [0,1] and take the best improving step. Existing weights shrink proportionally. If no step improves the loss beyond numerical tolerance, the current support remains. The requested budget is an upper bound. The greedy solution has no guarantee of global optimality.

[sketch.py](sketch.py) uses the dense distance matrix for small records. [contrast.py](contrast.py) uses sorted prefix sums for the initial weighted absolute differences and updates distances to the selected mixture incrementally. Tests compare the two paths and check the loss against direct CDF integration.

The held-out metric is the **integral of the absolute CDF gap**, the one-dimensional Wasserstein distance W1. Sorting the pooled distances gives an exact sum over successive gaps. This comparison needs no structural alignment. It describes per-pair marginal distributions and cannot recover joint correlations, kinetics, structural validity or the physical origin of heterogeneity.

## Between conditions in the FUS N-terminal region

I use all deposited models in each of [three PED records](SOURCES.md), with their recorded weights renormalized. I take 36 equally spaced landmarks from FUS 1 through 267, rounding to the nearest integer. Coordinate numbering starts three positions earlier because of the residual tag. This fixed grid gives broad coverage with a small public snapshot. It restricts conclusions to these landmarks.

I assign successive landmarks cyclically to four folds. In each fold, 27 landmarks supply 351 training pairs. The nine withheld landmarks supply 36 test pairs. I exclude every mixed pair. This allows both short and long separations in each test block. Only 144 of 630 possible pairs are scored across the four folds. A sensitivity run instead withholds contiguous blocks, changing the separations being tested.

I learn a separate display for each condition on training pairs only. No cross-condition gap is an input to selection. For every held-out pair I compute W1 between the two full references, then between the two compressed displays. Each comparison averages over test pairs and gives equal weight to each fold.

- `reference_A` and `sketch_A` are those two gaps. Larger means the conditions appear farther apart on this measure.
- `sketch_abs_error_A` is the average absolute change in the pair-specific gap. Averaging before taking absolute values would allow discrepancies to cancel.
- The random comparator draws k models independently with replacement under each record's normalized source weights. Each draw receives weight 1/k, including repeated draws. I average 100 repetitions per comparison, budget and fold with NumPy seed 20261206. The corresponding columns are `random_A` and `random_abs_error_A`.
- [Model IDs and display weights](results/contrast_models.csv) are fold-specific. The [fold scores](results/contrast_splits.csv) are rounded to seven decimals before the [summary](results/contrast.csv) is rounded to six.

The [sensitivity checks](results/sensitivity.csv) use three models per group. Contiguous folds give 1.64 Å with full references and 7.11 Å after selection. Equal source weights with the original interleaved folds give 4.05 and 12.96 Å. Both retain the direction of the effect.

I also randomly partition each of the condensed and dispersed records into halves ten times (seed 20261207), renormalize source weights within each half and repeat the four-fold comparison. The two full halves already differ because they contain different finite sets of models. The change after selection measures added distortion. These repetitions share coordinates and do not form independent biological replicates.

The [figure](results/fus.svg) spaces the five display budgets categorically. The apparent gap can grow because independent small discrete approximations put mass at different distances. This can happen even when both approximate their own broad source distributions reasonably well. The observed magnitudes depend on metric, positions, source weights and selection method.

## Supplementary display of pair distributions

[quantiles.py](quantiles.py) uses exactly the condensed/dispersed comparison's 144 scored pairs, with the same 36 pairs per fold and equal averaging across folds. The folds serve only to reproduce the averaging. **Every displayed pair is read in full.** There is no training or held-out prediction in this calculation.

For each pair and condition, take the left inverse of the normalized weighted empirical CDF at probabilities `(2r+1)/(2k)` for r from 0 to k−1. The left inverse returns the smallest distance whose cumulative mass reaches the requested probability. Archived weights have four decimal places. Multiplying by 10,000 yields integer masses for exact boundary comparisons. Give each selected value mass 1/k, retaining repeats.

For two such equal-mass summaries, W1 is the mean absolute difference between corresponding ordered values. [quantiles.csv](results/quantiles.csv) reports the full gap, the reconstructed gap and the mean absolute error computed **before** averaging across pairs. A close overall gap can coexist with errors of opposite sign. The summary gap need not approach the reference monotonically with k.

Storage grows with the number of pairs. Each pair uses its own k numbers per condition. A gallery instead shares a single set of models and weights across pairs within a fold. This direct summary has a different information budget. Matching quantile ranks across pairs cannot generally produce a joint conformation.

## Within one NMR deposition

The eight records use equal source weights as an explicit descriptive convention. I keep intrachain Cα pairs separated by at least four positions in the ordered coordinate list. This suppresses nearest-neighbor geometry. One representative protein chain is used per record.

I partition each ordered list into four roughly equal contiguous blocks. Selection sees only pairs with both endpoints outside the withheld block. Testing uses only pairs with both endpoints inside. Mixed pairs are excluded. This is a local extrapolation test. Cross-block distances do not enter the held-out score. All models remain available as candidate identities, and coordinate correlations can span block boundaries.

Five comparisons use budgets from one to five.

| Key | Display |
| --- | --- |
| sketch | Forward selection with learned weights |
| uniform | Same selected models, equal weights |
| medoid | Greedily add a center minimizing mean distance to the nearest center in D. Give each center the fraction of models assigned to it. |
| first | First k deposited models with equal weights |
| random | Exact expected W1 for a uniform k-subset without replacement and equal weights |

For random selection, at sorted gap r among n models the count h selected on its left is hypergeometric. Multiply the gap width by the expectation of `abs(h/k - r/n)`, then sum. The tests verify this against explicit enumeration.

[summary.csv](results/summary.csv) reports mean held-out W1 across four equally weighted folds (`heldout_A`) and the separate all-position fit (`full_A`). Their pair sets differ, so neither number is necessarily larger. [splits.csv](results/splits.csv) gives per-fold scores, counts and model weights. The full fit is suitable for illustration. Quoting its error as held-out performance would be misleading.

## Scope

All budget comparisons are descriptive. I report the full curves because a favorable result at three models can disappear at four. The entries were chosen for biological context and tractability. Multiple entries concern related domains. Fold scores share models, and the deposited models themselves can share restraints and modeling assumptions. No confidence interval or population claim follows from the number of atom pairs.

Sparse recovery has precedents, including [Berlin and colleagues](https://pubmed.ncbi.nlm.nih.gov/24093873/). Here the reference is a deposited ensemble. The methodological question is what a short presentation does to comparisons one might draw from it. Independent experimental validation, biological state populations, sequence design and function prediction are outside this test.
