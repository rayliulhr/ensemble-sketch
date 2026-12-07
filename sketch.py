"""Sparse summaries of deposited coordinate sets. All distances are in angstroms."""

from math import comb

import numpy as np


def pairs(x):
    """Columns are distances and rows are deposited models."""
    i, j = np.triu_indices(x.shape[1], 4)
    return np.linalg.norm(x[:, i] - x[:, j], axis=-1), i, j


def geometry(d):
    # L1 metric on distance profiles. No coordinate alignment is needed.
    return np.stack([np.abs(d - row).mean(axis=1) for row in d])


def sketches(D, maximum):
    """Forward sparse CDF matching, with an exact line search at each addition."""
    n = len(D)
    u = np.full(n, 1 / n)
    w = np.eye(n)[np.argmin(D @ u)]
    for k in range(1, maximum + 1):
        yield w.copy()
        if k == maximum:
            break
        choices = np.eye(n)
        delta = choices - w
        # Squared CDF error is -.5 (w-u)' D (w-u).
        slope = -(delta @ (D @ (w - u)))
        curvature = -np.sum((delta @ D) * delta, axis=1)
        step = np.clip(-slope / np.maximum(curvature, 1e-15), 0, 1)
        change = slope * step + 0.5 * curvature * step**2
        change[w > 0] = np.inf
        best = np.argmin(change)
        if change[best] < -1e-14:
            w = w + step[best] * delta[best]


def medoids(D, maximum):
    """Greedy facility location. Each center receives its Voronoi mass."""
    centers = []
    best = np.full(len(D), np.inf)
    for _ in range(maximum):
        loss = np.minimum(D, best).sum(axis=1)
        loss[centers] = np.inf
        centers.append(np.argmin(loss))
        best = D[centers].min(axis=0)
        a = np.array(centers)[D[centers].argmin(axis=0)]
        yield np.bincount(a, minlength=len(D)) / len(D)


class Score:
    """Exact 1D transport, averaged over distance columns."""

    def __init__(self, d):
        if d.shape[1] == 0:
            raise ValueError("Need nonempty distance columns")
        self.n = len(d)
        self.order = np.argsort(d, axis=0)
        self.gaps = np.diff(np.take_along_axis(d, self.order, axis=0), axis=0)
        self.f = np.arange(1, self.n)[:, None] / self.n

    def errors(self, w):
        return (self.gaps * np.abs(np.cumsum(w[self.order], axis=0)[:-1] - self.f)).sum(
            axis=0
        )

    def __call__(self, w):
        return self.errors(w).mean()

    def random(self, k):
        # At sorted gap r, a uniform k-subset contains h of the first r
        # models with hypergeometric probability. Average over all subsets.
        n = self.n
        expected = [
            sum(
                abs(h / k - r / n) * comb(r, h) * comb(n - r, k - h)
                for h in range(k + 1)
            )
            / comb(n, k)
            for r in range(1, n)
        ]
        return np.dot(expected, self.gaps.mean(axis=1))
