"""Preserve every model and source weight at a fixed grid of FUS landmarks."""

import hashlib
import io
import json
import tarfile
from urllib.request import urlopen

import numpy as np

from sources import ROOT

STATES = {"PED00493": "condensed", "PED00494": "dispersed", "PED00495": "denatured"}
# The first three coordinate positions belong to the residual tag.
GRID = np.rint(np.linspace(1, 267, 36)).astype(int)
DATA = ROOT / "data"


def trace(blob):
    ids = set(GRID + 3)
    weights = {}
    models = {}
    with tarfile.open(fileobj=io.BytesIO(blob), mode="r:gz") as t:
        for line in t.extractfile("pdbfile.pdb"):
            if (
                line.startswith(b"REMARK 400")
                and b"MODEL" in line
                and b"POPULATION" in line
            ):
                words = line.split()
                weights[int(words[3])] = float(words[5])
            if line.startswith(b"MODEL "):
                number = int(line.split()[1])
                if number in models:
                    raise ValueError("Repeated MODEL")
                models[number] = {}
            if (
                line.startswith(b"ATOM  ")
                and line[12:16] == b" CA "
                and line[21:22] == b"A"
            ):
                pos = int(line[22:26])
                if pos in ids:
                    if pos in models[number]:
                        raise ValueError("Repeated landmark")
                    models[number][pos] = [
                        round(1000 * float(line[j : j + 8])) for j in (30, 38, 46)
                    ]
    if list(models) != list(weights) or any(set(row) != ids for row in models.values()):
        raise ValueError("Inconsistent models")
    return {
        "model": np.array(list(models)),
        "weight": np.array(list(weights.values())),
        "position": GRID,
        "milliangstrom": np.array(
            [[row[p + 3] for p in GRID] for row in models.values()], dtype=np.int32
        ),
    }


def freeze(cache=None):
    manifest = {}
    for key, state in STATES.items():
        url = f"https://deposition.proteinensemble.org/v1/entries/{key}/ensembles/e001/ensemble-pdb"
        blob = (
            (cache / f"{key}.dat").read_bytes()
            if cache
            else urlopen(url, timeout=360).read()
        )
        a = trace(blob)
        path = DATA / f"{key}.npz"
        np.savez_compressed(path, **a)
        manifest[key] = {
            "state": state,
            "url": url,
            "archive_sha256": hashlib.sha256(blob).hexdigest(),
            "trace_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "models": len(a["model"]),
            "source_sum": round(float(a["weight"].sum()), 6),
        }
        print(key, manifest[key], flush=True)
    (DATA / "ped.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    freeze()
