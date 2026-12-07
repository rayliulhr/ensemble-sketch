# Data, attribution and snapshot verification

All coordinates come from public archives. I reduced them to ordered Cα positions and model identifiers. The PED snapshots also retain the supplied model weights. I computed the summaries, comparisons and figure in this repository.

## FUS N-terminal ensembles

Credit goes to Laura Esteban-Hofer, Leonidas Emmanouilidis, Maxim Yulikov, Frédéric H.-T. Allain and Gunnar Jeschke. See their [study of FUS residues 1–267](https://doi.org/10.1016/j.bpj.2024.01.023). The [Protein Ensemble Database](https://proteinensemble.org/) distributes its records under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The reduced PED arrays are adaptations under that license. The authors and database do not endorse this analysis.

| Record, ensemble e001 | Condition | Models | Sum of archived decimal weights |
| --- | --- | ---: | ---: |
| [PED00493](https://proteinensemble.org/entries/PED00493) | Condensed | 2,102 | 0.9838 |
| [PED00494](https://proteinensemble.org/entries/PED00494) | Dispersed | 551 | 1.0023 |
| [PED00495](https://proteinensemble.org/entries/PED00495) | Denatured | 181 | 0.9998 |

These are experimentally constrained ensemble models. They are distinct from the NMR panel below. The source study describes how the models were constructed and compared to measurements. This project only evaluates how well their deposited geometry survives compression.

[ped_sources.py](ped_sources.py) reads each archive's PDB file. Each MODEL record starts a new model. Chain A coordinates at FUS landmarks are stored as integer thousandths of an angstrom. The coordinate index is the FUS position plus three, accounting for the N-terminal tag. Each compressed NumPy file contains `position`, `model`, `milliangstrom` and the original decimal `weight` from REMARK 400. Analysis divides by the observed weight sum. [ped.json](data/ped.json) lists exact archive URLs, model counts and SHA-256 hashes.

## PDB panel

The [Worldwide Protein Data Bank](https://www.wwpdb.org/about/usage-policies) makes archive data available under CC0. Follow the linked records for depositor credit, primary publications and structural limitations.

| Entry | Chain | Structural context |
| --- | --- | --- |
| [6SNJ](https://www.rcsb.org/structure/6SNJ) | A | FUS RNA recognition motif (RRM) with U1 RNA |
| [2LA6](https://www.rcsb.org/structure/2LA6) | A | FUS RRM |
| [2LCW](https://www.rcsb.org/structure/2LCW) | A | FUS RRM |
| [6GBM](https://www.rcsb.org/structure/6GBM) | B | FUS RRM with RNA |
| [6G99](https://www.rcsb.org/structure/6G99) | B | FUS zinc finger with RNA |
| [4BS2](https://www.rcsb.org/structure/4BS2) | A | TDP-43 tandem RRMs with RNA |
| [5MPG](https://www.rcsb.org/structure/5MPG) | A | hnRNPA1 RRM1 with RNA |
| [5W3N](https://www.rcsb.org/structure/5W3N) | E | Central chain of the modeled FUS low-complexity fibril core |

The first seven are solution NMR entries. The last is a solid-state NMR fibril model. Its ordered core cannot stand in for the soluble disordered chain. RNA coordinates and contacts between chains are excluded throughout. The number of models is a deposition property.

[sources.py](sources.py) keeps ATOM Cα coordinates with blank or A alternate location, verifies identical ordered position lists across models and stores integer thousandths of an angstrom. [sources.json](data/sources.json) records URLs, hashes of decompressed PDB inputs and hashes of the reduced snapshots.

## Verification

The default analysis reads the committed snapshots and needs no network. The tests verify every reduced file against its manifest. To refresh from public archives, use a disposable copy and run `python sources.py` and `python ped_sources.py`. These commands replace the snapshots and manifests. Compare original input hashes with the committed manifests before treating any refresh as the same release. A different archive or ZIP implementation can change compressed bytes. Compare numerical contents separately when required.
