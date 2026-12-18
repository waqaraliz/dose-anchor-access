# Measured-dose access in transcriptomic dose-prediction benchmarks

Code accompanying the article:

> Ali W, Jan SM, Rizwan M, Imran M, Li J, Ma W, Wei D. Access to nearby measured doses reduces interpolation error in transcriptomic dose-prediction benchmarks.

The repository recomputes every score reported in the article from two public chemical perturbation screens, together with the bootstrap intervals, the additional analyses and all main and supplementary figures.

## Overview

Each interpolation reference predicts the expression profile at a withheld query dose from two measured anchor doses of the same drug. The interpolation rule (anchor mean, concentration-linear or log-linear), the target profiles and the error measure are held fixed; only the anchors change, between the measured doses adjacent to the query (nearer anchors) and the lowest and highest measured doses (endpoint anchors). Anchors are taken from the target drug (drug-matched) or pooled from the other drugs at the same doses.

| Screen | Accession | Design | Unit of analysis |
| --- | --- | --- | --- |
| Single-cell chemical screen | GEO GSM7056151 (GSE225775) | 3 glioblastoma cell lines, 22 drugs, vehicle and 0.01–10 µM | cell line × replicate label × drug |
| U2OS DRUG-seq screen | GEO GSE176150 | 14 drugs, vehicle and 8 doses (about 3.2-fold spacing), 3 preparations | preparation |

## Repository layout

| Folder | Contents |
| --- | --- |
| `single_cell/` | Cell-to-condition assignment from the hash design fields, streaming group means and anchor losses, drug-matching and replicate-label comparisons |
| `u2os/` | Plate acquisition and decoding, preparation means and the prespecified preparation contrasts; unit tests and pinned software versions |
| `protocol/` | U2OS analysis protocol fixed before the expression data were downloaded (`PROTOCOL_V2.json`, SHA-256 `ef311b83950c57d7c2f0f8f943451a4038f660c03f25f7fa51a099a900dee647`) |
| `bootstrap/` | Drug-clustered bootstrap for the single-cell screen (Supplementary Table S7) |
| `analyses/` | Anchor-distance series, per-query reductions, alternative error measures, per-preparation and two-way bootstrap intervals, rank correlation and exclusion of the most abundant features |
| `analyses/learned_models/` | The two dose-response models of Fig. 7 (model 1, latent cross-drug model; model 2, shared-sigmoid model), fitted under nearer, endpoint and all-but-query access, and the summary tables |
| `figures/` | Scripts and source data for Figs 1–7 and Supplementary Figs S1–S13 |

## Data

Raw data are available from GEO under the accessions above and are not redistributed here. The processed data used by `bootstrap/` and `analyses/` (U2OS preparation means, single-cell group means and the stored per-unit losses) are archived on Zenodo (https://doi.org/10.5281/zenodo.25094697). Download and extract the archive so that the repository contains:

```
data/
  u2os/          batch_1_means.npz, batch_2_means.npz, batch_3_means.npz, LOSSES.csv, ...
  single_cell/   group_means.sqlite, losses.csv, ...
```

Another location can be given with the environment variable `DOSE_ANCHOR_DATA`.

## Installation

Python 3.10 or later.

```
pip install -r requirements.txt
```

## Reproducing the results

| Article item | Command | Output |
| --- | --- | --- |
| Single-cell group means and anchor losses | `single_cell/analysis_child.py` (run configuration given with `--permit`), `single_cell/specificity.py` | group means, losses, drug-matching ratios |
| U2OS preparation means and preparation contrasts (Fig. 2, Table 2) | `u2os/acquire.py` → `u2os/streaming_decode_v2.py` → `u2os/bounded_plate_reduction_v2.py` → `u2os/analyze_v2.py` | `LOSSES.csv`, `BATCH_SUMMARY.csv`, `RESULT.json` |
| Drug-clustered bootstrap (Table 2, Supplementary Table S7) | `cd bootstrap && python ci.py ../data && python boot.py` | `Supplementary_Table_S7_bootstrap.csv` |
| Anchor distance, per-query reductions and alternative error measures (Fig. 6) | `python analyses/distance_and_measures.py` | `results/distance_and_measures/*.csv` |
| Per-preparation and two-way bootstrap, rank correlation, exclusion of abundant features | `python analyses/robustness_analyses.py` | `results/robustness_results.json` |
| Learned dose-response models (Fig. 7, Additional file 1: Table S8) | `python analyses/learned_models/run.py u2os`, `python analyses/learned_models/run.py sc`, then `python analyses/learned_models/summarize.py` | `results/learned_models/*_model_losses.csv` and the Fig. 7 tables |
| Additional summaries of the two screens | `python analyses/u2os_additional.py`, `python analyses/single_cell_additional.py` | printed tables |
| Main figures | `cd figures && python figure1_overview.py` (and `figure2.py` … `figure7.py`) | `figures/output/Figure1.png` … `Figure7.png` |
| Supplementary figures | `cd figures && python supplementary_figures.py` | `figures/output/FigureS1.png` … `FigureS6.png` |
| Supplementary figures S7–S13 | `cd figures && DOSE_ANCHOR_DATA=/path/to/dose-anchor-access-data python supplementary_extra.py` | `figures/output/FigureS7.png` … `FigureS13.png` |

The figure scripts read only the tables in `figures/source_data/`. `run.py` fits model 1 with five seeds (0–4) and 2,000 Adam steps per task and uses all available CPU cores; the U2OS run is the longer of the two. Refitting model 1 on another machine can change its losses in the fifth significant digit through floating-point differences; `summarize.py` reproduces the stored Fig. 7 tables exactly from the stored losses. Fixed random seed for all resampling: 20261201 (NumPy `default_rng`, 10,000 resamples). Tests: in `u2os/`, run `python test_analyze.py`, `python test_decode_support.py` and `python test_streaming_v2.py`; in `single_cell/`, run `python -m unittest test_metadata_mapper` (uses the public GSM7056151 hash sample sheet in `single_cell/fixtures/`).

## License

Code: MIT License (see `LICENSE`). Derived tables and figures: CC0 1.0. The U2OS plate metadata in `u2os/sources/` are redistributed under their original license (`drugseq2022_LICENSE`).

## Citation

Please cite the article above; citation metadata are given in `CITATION.cff`.

## Contact

Dongqing Wei, School of Life Sciences and Biotechnology, Shanghai Jiao Tong University (dqwei@sjtu.edu.cn).
