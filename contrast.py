"""How much does severe compression distort a contrast between FUS ensembles?"""

from itertools import combinations

import numpy as np

from benchmark import save
from ped_sources import DATA, STATES

SIZES = (1, 3, 5, 10, 20)


def to_target(d, u):
    # For every model i compute sum_j u_j * D_ij, using prefix sums at each gap.
    order = np.argsort(d, axis=0)
    values = np.take_along_axis(d, order, axis=0)
    mass = u[order]
    left = np.cumsum(mass, axis=0) * values - np.cumsum(mass * values, axis=0)
    total = (mass * values).sum(axis=0) - values
    unsorted = np.empty_like(d)
    np.put_along_axis(unsorted, order, 2 * left + total, axis=0)
    return unsorted.mean(axis=1)


def fit(d, u, maximum=20):
    target = to_target(d, u)
    idx = np.argmin(target)
    w = np.eye(1, len(d), idx)[0]
    current = np.abs(d - d[idx]).mean(axis=1)
    yield w.copy()
    for _ in range(1, maximum):
        slope = target - current - w @ (target - current)
        curvature = 2 * current - w @ current
        step = np.clip(-slope / np.maximum(curvature, 1e-15), 0, 1)
        change = slope * step + 0.5 * curvature * step**2
        change[w > 0] = np.inf
        idx = np.argmin(change)
        if change[idx] < -1e-14:
            a = step[idx]
            w *= 1 - a
            w[idx] += a
            current = (1 - a) * current + a * np.abs(d - d[idx]).mean(axis=1)
        yield w.copy()


def transport(x, wx, y, wy):
    """Pairwise W1 between two possibly different collections of models."""
    d = np.concatenate((x, y))
    mass = np.concatenate((wx, -wy))
    order = np.argsort(d, axis=0)
    gaps = np.diff(np.take_along_axis(d, order, axis=0), axis=0)
    return (np.abs(np.cumsum(mass[order], axis=0)[:-1]) * gaps).sum(axis=0)


def read(key):
    with np.load(DATA / f"{key}.npz") as f:
        x = f["milliangstrom"] / 1000
        w = f["weight"]
        if np.any(w < 0) or not np.all(np.isfinite(w)):
            raise ValueError("Bad source weight")
        i, j = np.triu_indices(x.shape[1], 1)
        return np.linalg.norm(x[:, i] - x[:, j], axis=2), w / w.sum(), i, j


def run():
    data = {name: read(key) for key, name in STATES.items()}
    rng = np.random.default_rng(20261206)
    ids = {}
    for key, name in STATES.items():
        with np.load(DATA / f"{key}.npz") as source:
            ids[name] = source["model"]
    selected = []
    rows = []
    for fold in range(4):
        reference = {}
        sketches = {}
        for name, (d, u, i, j) in data.items():
            train = (i % 4 != fold) & (j % 4 != fold)
            test = (i % 4 == fold) & (j % 4 == fold)
            reference[name] = (d[:, test], u)
            for k, w in enumerate(fit(d[:, train], u), 1):
                if k in SIZES:
                    for mid, weight in zip(ids[name][w > 0], w[w > 0]):
                        selected.append(
                            {
                                "state": name,
                                "fold": fold + 1,
                                "k": k,
                                "model": int(mid),
                                "weight": round(float(weight), 10),
                            }
                        )
                    sketches[name, k] = (d[w > 0][:, test], w[w > 0])
        for a, b in combinations(data, 2):
            target = transport(*reference[a], *reference[b])
            for k in SIZES:
                observed = transport(*sketches[a, k], *sketches[b, k])
                draws = []
                for _ in range(100):
                    random = []
                    for name in (a, b):
                        d, u = reference[name]
                        random.extend(
                            (d[rng.choice(len(u), size=k, p=u)], np.full(k, 1 / k))
                        )
                    draws.append(transport(*random))
                draws = np.array(draws)
                scores = {
                    "reference_A": target.mean(),
                    "sketch_A": observed.mean(),
                    "sketch_abs_error_A": np.abs(observed - target).mean(),
                    "random_A": draws.mean(),
                    "random_abs_error_A": np.abs(draws - target).mean(),
                }
                rows.append(
                    dict(
                        state_a=a,
                        state_b=b,
                        k=k,
                        fold=fold + 1,
                        **{key: round(float(v), 7) for key, v in scores.items()},
                    )
                )
    save("contrast_models.csv", selected)
    save("contrast_splits.csv", rows)
    out = []
    for a, b in combinations(data, 2):
        for k in SIZES:
            group = [
                r for r in rows if (r["state_a"], r["state_b"], r["k"]) == (a, b, k)
            ]
            out.append(
                dict(
                    state_a=a,
                    state_b=b,
                    k=k,
                    **{
                        name: round(float(np.mean([r[name] for r in group])), 6)
                        for name in scores
                    },
                )
            )
    save("contrast.csv", out)


if __name__ == "__main__":
    run()
