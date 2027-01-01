# Ensemble Sketch

**How much can a handful of structures exaggerate a difference between two states of FUS?**

Hongrui Liu · Protein disorder and structural ensembles

**[Try the interactive demo on Hugging Face](https://huggingface.co/spaces/rayliulhr/protein-evidence?project=ensemble-sketch).** Change the number of FUS structures sampled from each condition and compare the gap with the full ensembles.

[Interactive project](https://hongruiliu.org/ai.html#ensemble-sketch) · [中文](README.zh.md) · [Methods](METHODS.md) · [Source records and attribution](SOURCES.md) · [Results](results/)

In the lab I study how poly(ADP-ribose), or PAR, helps FUS gather at sites of DNA damage. A picture of one protein conformation can be compelling. For a disordered chain, I wanted to know how much of the apparent difference between two pictures comes from choosing what to show.

I built a small unsupervised model that selects existing conformers and assigns display weights. It learns from one set of positions along the chain. I then ask how well the selected models preserve distance distributions at positions the algorithm never used for selection.

## The FUS comparison

I used three experimentally constrained ensembles of the disordered FUS N-terminal region from [Esteban-Hofer and colleagues](https://doi.org/10.1016/j.bpj.2024.01.023). These are public models of different solution conditions. My work on PAR motivated the question. These comparisons alone cannot establish an effect of PAR.

For each pair of landmarks along the chain, each condition gives a distribution of distances. I measure how far one distribution would have to move, on average, to match the other. I average that quantity over held-out pairs. Larger values mean the two sets look more different by this measure.

![Compressed displays enlarge the gap between FUS ensembles. Halves of a single record show a similar effect.](results/fus.svg)

The full condensed and dispersed records give a gap of **4.54 Å**. Selecting three models per condition raises it to **13.03 Å**, almost three times as large. Random sampling does worse. Even with 20 learned representatives the gap is 7.18 Å.

| Models per condition | Learned display (Å) | Random display, mean (Å) |
| ---: | ---: | ---: |
| 1 | 14.09 | 26.09 |
| 3 | 13.03 | 19.45 |
| 5 | 11.49 | 15.71 |
| 10 | 9.03 | 12.22 |
| 20 | 7.18 | 9.30 |

**What happens if the condition stays the same?** I split the condensed record into two halves ten times. The gap between the halves ranged from 1.84 to 3.49 Å. After independently selecting three models from each half, it ranged from 11.95 to 14.22 Å. That range contains the 13.03 Å seen across conditions. These splits reuse one record, so the range describes sensitivity to selection.

A short gallery can illustrate possible shapes. For a claim about how two ensembles differ, I would show the full distributions alongside the gallery. This result concerns the choice of representation. It does not invalidate the original experimental analysis.

[All three conditions](results/contrast.csv) · [Individual folds](results/contrast_splits.csv) · [Same-condition and sensitivity checks](results/sensitivity.csv)

## What I would show alongside the structures

When space is tight, I can summarize each plotted distance distribution directly. With three marks per condition I show its weighted 1/6, 1/2 and 5/6 quantiles. Giving each mark equal mass recovers a mean gap of **4.46 Å**, close to the full 4.54 Å. Individual pairs still differ. Their mean absolute gap error is **0.43 Å**.

| Marks per pair per condition | Reconstructed gap (Å) | Mean absolute pairwise gap error (Å) |
| ---: | ---: | ---: |
| 1 | 4.13 | 0.97 |
| 3 | 4.46 | 0.43 |
| 5 | 4.49 | 0.31 |
| 10 | 4.52 | 0.19 |
| 20 | 4.51 | 0.12 |

This is a reporting option. It reads the full distribution at every plotted pair and stores separate values for each pair. Its information and storage budget differ from those of a gallery. There is no held-out prediction, and the marks across pairs need never coexist in any one structure.

[Quantile results](results/quantiles.csv) · [Calculation](quantiles.py)

## Does learning help choose a small gallery?

I also tested eight NMR depositions, including FUS RNA-binding domains, a FUS fibril, TDP-43 and hnRNPA1. Here the question is how well a short display reproduces **one record**. Lower error is better.

At three models, the learned selection had lower held-out error than the exact random-subset average in eight of eight entries. It beat a greedy medoid baseline in seven. Giving those same selected models learned weights improved on equal weights in only three. At four models the random comparison fell to five wins in eight. The panel is small and several records describe related structures.

For [6SNJ](https://www.rcsb.org/structure/6SNJ), a FUS RNA recognition domain with RNA, a three-model display gave 0.188 Å held-out error versus 0.204 Å for random selection. Refitting on all eligible positions for illustration selects deposited models 11, 4 and 12. Their display weights are about 35%, 35% and 30%. These weights describe a compressed picture. They carry no estimate of physical occupancy or time.

[Every budget and baseline](results/summary.csv) · [Selections and fold errors](results/splits.csv)

## Reproduce locally

The numerical snapshots are included. Python 3.11 or later and NumPy are sufficient. The reference run used Python 3.14.2 and NumPy 2.4.6.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python benchmark.py
python contrast.py
python sensitivity.py
python quantiles.py
python figure.py
python -m unittest -v
```

The analysis learns separate summaries within each deposition. It does not generate new molecules or estimate biological activity. The contribution is a reproducible test of how compression changes a scientific comparison. Sparse ensemble selection has a substantial history, including [Berlin et al.](https://pubmed.ncbi.nlm.nih.gov/24093873/).

Related work by Hongrui Liu includes the [experimental structure atlas](https://github.com/rayliulhr/fus-structure-atlas) and [Disorder Coverage Audit](https://github.com/rayliulhr/disorder-coverage-audit).
