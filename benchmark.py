"""Within-entry block validation. Source model identities stay fixed."""

import csv
from collections import defaultdict

import numpy as np

from sketch import Score, geometry, medoids, pairs, sketches
from sources import PANEL, ROOT, load

OUT = ROOT / "results"


def save(name, rows):
    with (OUT / name).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def blocks(n, i, j, count=4):
    for block in np.array_split(np.arange(n), count):
        a, b = np.isin(i, block), np.isin(j, block)
        yield ~(a | b), a & b


def score(train, test, models):
    D = geometry(train)
    metric = Score(test)
    n = len(D)
    for k, (w, m) in enumerate(zip(sketches(D, 5), medoids(D, 5)), 1):
        for method, v in [
            ("sketch", w),
            ("uniform", (w > 0) / np.count_nonzero(w)),
            ("medoid", m),
            ("first", (np.arange(n) < k) / k),
            ("random", None),
        ]:
            loss = metric.random(k) if v is None else metric(v)
            selected = (
                ""
                if v is None
                else " ".join(f"{mid}={a:.10f}" for mid, a in zip(models, v) if a > 0)
            )
            yield k, method, loss, selected


def run():
    splitrows, summary = [], []
    for pdb, (chain, label) in PANEL.items():
        x, models = load(pdb)
        d, i, j = pairs(x)
        by = defaultdict(list)
        all_pairs = np.ones(len(i), dtype=bool)
        for fold, (train, test) in enumerate(
            [(all_pairs, all_pairs), *blocks(x.shape[1], i, j)]
        ):
            for k, method, loss, selected in score(d[:, train], d[:, test], models):
                splitrows.append(
                    {
                        "pdb": pdb,
                        "fold": fold or "full",
                        "train_pairs": train.sum(),
                        "test_pairs": test.sum(),
                        "k": k,
                        "method": method,
                        "error_A": f"{loss:.8f}",
                        "weights": selected,
                    }
                )
                by[k, method].append(loss)
        for (k, method), (full, *held) in by.items():
            summary.append(
                {
                    "pdb": pdb,
                    "chain": chain,
                    "label": label,
                    "models": len(x),
                    "positions": x.shape[1],
                    "k": k,
                    "method": method,
                    "heldout_A": f"{np.mean(held):.8f}",
                    "full_A": f"{full:.8f}",
                }
            )
    save("splits.csv", splitrows)
    save("summary.csv", summary)


if __name__ == "__main__":
    run()
