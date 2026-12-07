"""Freeze compact C-alpha traces with source and derived checksums."""

import gzip
import hashlib
import json
import urllib.request
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
PANEL = {
    "6SNJ": ("A", "FUS RRM with U1 RNA"),
    "2LA6": ("A", "FUS RRM"),
    "2LCW": ("A", "FUS RRM"),
    "6GBM": ("B", "FUS RRM with RNA"),
    "6G99": ("B", "FUS zinc finger with RNA"),
    "4BS2": ("A", "TDP-43 tandem RRMs with RNA"),
    "5MPG": ("A", "hnRNPA1 RRM1 with RNA"),
    "5W3N": ("E", "FUS low-complexity fibril (central chain)"),
}


def parse(raw, chain):
    models = {}
    for line in raw.decode("ascii").splitlines():
        if line.startswith("MODEL "):
            model = int(line[10:14])
            models[model] = {}
        elif (
            line.startswith("ATOM  ")
            and line[21] == chain
            and line[12:16] == " CA "
            and line[16] in " A"
        ):
            pos = line[22:27].strip()
            if pos in models[model]:
                raise ValueError("Duplicate position")
            models[model][pos] = [
                round(1000 * float(line[j : j + 8])) for j in (30, 38, 46)
            ]
    pos = list(next(iter(models.values())))
    if len(pos) < 16 or any(list(m) != pos for m in models.values()):
        raise ValueError("Expected a common ordered coordinate set")
    return {
        "positions": pos,
        "models": list(models),
        "milliangstrom": [list(m.values()) for m in models.values()],
    }


def load(key):
    doc = json.loads((ROOT / "data" / f"{key}.json").read_text())
    return np.array(doc["milliangstrom"]) / 1000, np.array(doc["models"])


def freeze(cache=None):
    manifest = {}
    for key, (chain, label) in PANEL.items():
        url = f"https://files.rcsb.org/download/{key}.pdb.gz"
        raw = gzip.decompress(
            (cache / f"{key}.gz").read_bytes()
            if cache
            else urllib.request.urlopen(url, timeout=90).read()
        )
        doc = parse(raw, chain)
        data = (json.dumps(doc, separators=(",", ":")) + "\n").encode()
        (ROOT / "data" / f"{key}.json").write_bytes(data)
        manifest[key] = {
            "label": label,
            "chain": chain,
            "url": url,
            "pdb_sha256": hashlib.sha256(raw).hexdigest(),
            "trace_sha256": hashlib.sha256(data).hexdigest(),
        }
        print(key, len(doc["models"]), len(doc["positions"]))
    (ROOT / "data" / "sources.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    freeze()
