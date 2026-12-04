# Predicting the spin–orbit spillage with OGCNN

Tanveer Muntaseer, with Paul C. H. Li, Department of Chemistry, Simon Fraser University.

This repository holds the work behind the paper *From 36,383 Structures to a Short List: How We
Predict the Spin–Orbit Spillage with OGCNN* (preprint in preparation for arXiv, cond-mat.mtrl-sci).

In short, we train the Orbital Graph Convolutional Neural Network (OGCNN, Karamad *et al.*, Phys. Rev.
Materials 4, 093801, 2020) on the 11,376 JARVIS-DFT materials that have a published spin–orbit
spillage, and then use it to screen 36,383 Materials Project structures, which gives 44 candidate
topological materials. On a held-out test set the regression MAE is 0.41 and the classifier ROC AUC is 0.79.
For BaMg2Bi2, which was kept out of training completely, the model predicts 1.98, against 2.075
from DFT.

## Layout

| path | what it is |
|---|---|
| `writeup/` | The paper: LaTeX source (`ogcnn_spillage_writeup.tex`), compiled PDF, figures, and the scripts used for it (`code/`). `ogcnn_spillage_writeup_v1.*` is the earlier single-author draft. |
| `writeup/arxiv_submission/` | The exact files for the arXiv upload (the .tex file plus the figures it uses). `writeup/arxiv_metadata.txt` has the text for arXiv's form. |
| `reproduce/` | The DFT side: Quantum ESPRESSO input decks, `compute_spillage.py`, and run logs that reproduce the BaMg2Bi2 spillage (2.094 vs 2.075). `README.md` and `WALKTHROUGH.md` explain each step. |
| `reproduce/ogcnn_results/` | The OGCNN runs (regression, regression with an LR schedule, classification), their logs, test predictions and plots, plus the Materials Project screening (`mp_predictions/`) and the comparison with the earlier OGCNN run (`sepehr_comparison/`). |
| `SOC_save_share/` | A listing and metadata from the QE SOC save directory (the 35 MB `wfc1.hdf5` is not included). |
| `36383 materials.csv` | The Materials Project list that was screened. |
| `candidates_44 plus.csv` | The 44 candidates, with extra columns. |
| `jv4053.xml` | The JARVIS-DFT record for BaMg2Bi2 (JVASP-4053). |

## What is not in this repository

- **Other people's papers.** The OGCNN paper and D. Q. Nguyen's QE spillage note are cited in the paper but not included here.
- **Pseudopotentials** (`*.upf`). `reproduce/get_pseudos.sh` downloads them from PseudoDojo.
- **The large QE wavefunction file.** Rerun `reproduce/run_all.sh` to regenerate it.
- **A Materials Project API key.** `download_mp.py` reads one from `MP_API_KEY` or `~/.mp_api_key`, so it never lives in the code.

## Rebuilding the paper

```
cd writeup
pdflatex ogcnn_spillage_writeup.tex
pdflatex ogcnn_spillage_writeup.tex
```
