"""Describe visible pairs directly with weighted empirical midpoint quantiles."""

import numpy as np

from benchmark import save
from contrast import DATA, SIZES, read, transport


def midpoint(d, counts, k):
    """Inverse empirical CDF at (2r+1)/(2k), r=0,...,k-1. Integer weight units."""
    counts = np.asarray(counts)
    if (
        k < 1
        or counts.dtype.kind not in "iu"
        or counts.shape != (len(d),)
        or (counts < 0).any()
        or counts.sum() <= 0
    ):
        raise ValueError(
            "Use positive k and nonnegative integer masses with positive sum"
        )
    order = np.argsort(d, axis=0)
    # Cross multiplication makes exact CDF-boundary ties deterministic.
    cumulative = np.cumsum(counts[order], axis=0) * (2 * k)
    targets = (2 * np.arange(k) + 1) * counts.sum()
    result = np.empty((k, d.shape[1]))
    for column in range(d.shape[1]):
        ranks = np.searchsorted(cumulative[:, column], targets, side="left")
        result[:, column] = d[order[ranks, column], column]
    return result


def run():
    groups = []
    for key in ("PED00493", "PED00494"):
        d, u, i, j = read(key)
        with np.load(DATA / f"{key}.npz") as source:
            raw = source["weight"]
        counts = np.rint(raw * 10000).astype(np.int64)
        if not np.array_equal(counts / 10000, raw):
            raise ValueError("Expected four-decimal source weights")
        groups.append((d, u, counts, i, j))
    rows = []
    for k in SIZES:
        folds = []
        for fold in range(4):
            full = []
            displays = []
            for d, u, counts, i, j in groups:
                shown = d[:, (i % 4 == fold) & (j % 4 == fold)]
                full.extend((shown, u))
                displays.append(midpoint(shown, counts, k))
            target = transport(*full)
            # W1 between equal-mass, sorted quantiles matches corresponding ranks.
            gap = np.abs(displays[0] - displays[1]).mean(axis=0)
            folds.append((target.mean(), gap.mean(), np.abs(gap - target).mean()))
        reference, gap, error = np.mean(folds, axis=0)
        rows.append(
            {
                "k": k,
                "reference_A": round(reference, 6),
                "quantile_A": round(gap, 6),
                "quantile_abs_error_A": round(error, 6),
            }
        )
    save("quantiles.csv", rows)


if __name__ == "__main__":
    run()
