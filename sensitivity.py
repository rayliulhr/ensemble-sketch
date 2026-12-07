"""Stress tests on the condensed/dispersed presentation at a three-model budget."""

import numpy as np

from benchmark import save
from contrast import fit, read, transport


def compare(left, right, fold, contiguous=False):
    indices = np.arange(36)
    withheld = np.array_split(indices, 4)[fold] if contiguous else indices[fold::4]

    def reduce(item):
        d, w, i, j = item
        a, b = np.isin(i, withheld), np.isin(j, withheld)
        v = list(fit(d[:, ~(a | b)], w, 3))[-1]
        test = d[:, a & b]
        return (test, w), (test[v > 0], v[v > 0])

    x, s = reduce(left)
    y, t = reduce(right)
    return transport(*x, *y).mean(), transport(*s, *t).mean()


def subset(item, index):
    d, w, i, j = item
    return d[index], w[index] / w[index].sum(), i, j


def run():
    a, b = read("PED00493"), read("PED00494")
    rng = np.random.default_rng(20261207)
    rows = []

    def record(test, rep, left, right, contiguous=False):
        values = np.mean(
            [compare(left, right, f, contiguous) for f in range(4)], axis=0
        )
        rows.append(
            {
                "test": test,
                "repeat": rep,
                "reference_A": round(values[0], 6),
                "sketch_A": round(values[1], 6),
            }
        )

    record("main", 1, a, b)
    record("contiguous", 1, a, b, True)

    def uniform(x):
        return (x[0], np.ones(len(x[1])) / len(x[1]), *x[2:])

    record("uniform_source", 1, uniform(a), uniform(b))
    for name, item in [("condensed", a), ("dispersed", b)]:
        for rep in range(1, 11):
            left, right = np.array_split(rng.permutation(len(item[0])), 2)
            record(name + "_halves", rep, subset(item, left), subset(item, right))
    save("sensitivity.csv", rows)


if __name__ == "__main__":
    run()
