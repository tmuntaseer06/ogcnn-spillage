# OGCNN trained on JARVIS spin-orbit spillage — first results (2026-09-17)

Everything here was produced overnight on the laptop (WSL, RTX 4060) with the OGCNN
code of Karamad et al. (github.com/RishikeshMagar/OGCNN, branch
`Orbital-Graph-Convolutional-Neural-Network`) and the JARVIS-DFT `dft_3d` dataset.

## Data

| item | value |
|---|---|
| JARVIS entries with a spillage value | 11,377 |
| used for training / validation / test (80 / 10 / 10 %) | 9,101 / 1,137 / 1,139 |
| held out completely (never seen by the model) | BaMg2Bi2, JVASP-4053 |
| structures that failed featurization | 0 |

Labels: regression uses the raw spillage; classification uses spillage > 0.5 → 1
(4,705 positives of 11,376).

## Regression run (`run_regression/`)

Test set of 1,139 materials, best checkpoint chosen on validation MAE (epoch 67):

| metric | OGCNN (this run) | reference (ALIGNN paper, same JARVIS target) |
|---|---|---|
| MAE | **0.407** | MAD 0.52, CFID 0.39, CGCNN 0.40, ALIGNN 0.35 |
| predict-the-mean baseline (MAD) on our test split | 0.498 | |
| RMSE | 0.604 | |
| Pearson r / Spearman ρ | 0.47 / 0.54 | |
| used as a classifier at spillage > 0.5: ROC AUC | 0.766 | Choudhary 2021 GBDT: 0.81 |

Blind prediction for the held-out BaMg2Bi2: **1.98** (JARVIS DFT 2.075, our QE
reproduction 2.094). See `holdout_BaMg2Bi2_prediction.csv`.

Files: `summary.txt` (all numbers), `pred_vs_actual.png`, `learning_curve.png`,
`test_results.csv` (id, DFT spillage, predicted spillage for every test material),
`train.log`.

Observations
- The model is about as good as CGCNN on this target and a bit worse than ALIGNN.
  Spillage is one of the hardest JARVIS targets (MAD/MAE only ~1.2 to 1.5 for every model).
- In `pred_vs_actual.png` the DFT values cluster near 0, 1, 2, 3: spillage roughly
  counts band inversions, so it is almost an integer. The network predicts a smooth
  number, which is why a threshold (classifier) view is also useful.
- Validation MAE stops improving after ~10 epochs and then just fluctuates (the
  learning rate is never lowered in the default settings). A learning-rate schedule
  or early stopping is an easy next improvement.

## Classification run (`run_classification/`)

Same split, label = spillage > 0.5 (460 positives of 1,139 in the test set). Best
checkpoint chosen on validation AUC (epoch 19).

| metric | OGCNN (this run) | reference |
|---|---|---|
| ROC AUC | **0.791** | Choudhary 2021 GBDT on CFID: 0.81 |
| accuracy / precision / recall at P > 0.5 | 0.72 / 0.66 / 0.65 | |
| confusion [[TN FP] [FN TP]] | [[523 156] [162 298]] | |

Blind check on the held-out BaMg2Bi2: **P(topological) = 0.99** (true label 1).
See `holdout_BaMg2Bi2_probability.csv`. Files: `summary.txt`, `roc.png`,
`learning_curve.png`, `test_results.csv` (id, label, probability), `train.log`.

The classifier trained directly on labels (AUC 0.79) is only slightly better than
thresholding the regression output (AUC 0.77), so one regression model can serve both
purposes, which is what Paul asked for.

## Helper scripts in this folder

- `make_ogcnn_dataset.py` (in `reproduce/`): pulls every JARVIS entry with a spillage
  value and writes the CIFs, `id_prop.csv` and `atom_init.json`.
- `make_labels.py`: writes the regression and classification label files and holds
  out JVASP-4053.
- `precompute_features.py`: featurizes all CIFs in parallel into the cache.
- `analyze.py`: metrics, plots and `summary.txt` for a finished run.
- `predict_dir.py`: predict spillage (or probability) for any folder of CIFs with a
  trained model. This is the piece that would be pointed at the 35,000 Materials
  Project structures.

## Learning-rate schedule test (`run_regression_lr_schedule/`, 2026-09-23)

Same data, split and seed as the first regression run. Only change: the learning rate
drops 10x at epoch 25 and again at epoch 60 (`--lr-milestones 25 60`).

| | first run | with schedule |
|---|---|---|
| best validation MAE | 0.364 (epoch 67) | 0.367 (epoch 14) |
| test MAE | 0.407 | 0.391 |
| ROC AUC (regression output, threshold 0.5) | 0.766 | 0.774 |
| BaMg2Bi2 prediction (DFT 2.075) | 1.98 | 1.55 |

What it means
- After the rate drops, validation error settles at 0.38 to 0.39 and never beats the
  early epochs. The schedule made training smoother, not more accurate.
- The best checkpoint here is from epoch 14, before the schedule changes anything. The
  first 24 epochs are identical in both runs (same seed), so this is the same model the
  first run had at epoch 14. The lower test MAE comes from picking a different
  checkpoint, not from the schedule.
- So test MAE moves between about 0.39 and 0.41 depending on which checkpoint is picked,
  and one material's prediction can move by 0.4. Differences smaller than that between
  models are noise. The model's limit on this data is about 0.36 to 0.37 on validation.

## Predictions for Paul's Materials Project list (`mp_predictions/`, 2026-09-24)

Paul's list has 36,383 Materials Project ids. All of them are in the 46,744-id list
from the original CGCNN paper, so they are 2018-era ids.

| | count |
|---|---|
| structures taken from JARVIS (matched through JARVIS's `reference` field) | 18,354 |
| structures downloaded from the Materials Project API | 18,025 (18 of them deprecated ids) |
| ids that no longer exist anywhere (`not_found.txt`) | 4 |
| **predicted** | **36,379** |
| already have a JARVIS DFT spillage (were in our training data) | 7,163 |
| no DFT spillage anywhere (real new predictions) | 29,216 |

Featurization had no failures. Sanity check: the 710 list materials that were in our
test split give MAE 0.403, the same as the test set. BaMg2Bi2 (mp-29209) is on the
list: predicted 1.98, P = 0.99.

Of the 29,216 new materials, 3,063 are flagged by both models (spillage > 0.5 and
P > 0.5), but most of those are metals. Keeping only a small band gap (0 to 0.5 eV;
JARVIS OptB88vdW gap where available, otherwise the Materials Project PBE gap) leaves 123.
Those are checked with physics flags:
- **no element with Z >= 50**: spin-orbit coupling is too weak. The model gives every
  pure-carbon structure ~2.7 because the only pure carbon in training is a metal with
  spillage 2.0.
- **f-electron element** (U, Ce, La, ...): all 43 uranium training materials are metals
  with high spillage, so the model marks insulating uranium oxides as topological.
- **rarely seen element**: fewer than 20 training structures contain it.

**44 candidates pass all flags** (`candidates.csv`, trust = ok). They are dominated by
Bi, Te, Se, Pb and Sn compounds, and include Mg3Bi2 and PbBi2Se4 (listed as Bi2PbSe4),
which are already known topological materials from experiments. So the ranking picks
up real physics once the artifacts are removed.

Main limitation: the model never sees the band gap and ~80% of its training data are
metals, so on its own it cannot tell a topological insulator from a metal. The gap
filter and flags do that job afterwards. The next real check is a DFT spillage
calculation (our QE pipeline) on a few of the top candidates.

Files: `predictions.csv` (every id: source, JARVIS id, formula, gaps, DFT spillage if
known, whether it was in training, predicted spillage, probability), `candidates.csv`,
`mp_meta.csv` (downloaded structures), `not_found.txt`, and the scripts.

To redo the download: save a Materials Project API key in `~/.mp_api_key`
(`chmod 600`), then `bash ~/qe/finish_mp_download.sh`. It skips structures already
downloaded. Featurizing the 18,025 downloaded structures took 55 minutes.

## How to rerun (WSL)

```bash
source ~/miniforge3/bin/activate ogcnn
cd ~/qe/ogcnn
cp spillage_all/id_prop_regression.csv spillage_all/id_prop.csv      # or id_prop_classification.csv
mkdir -p run_reg && cd run_reg
python -u ~/qe/ogcnn/OGCNN/main.py --task regression --epochs 100 -b 32 \
    --train-ratio 0.8 --val-ratio 0.1 --test-ratio 0.1 ~/qe/ogcnn/spillage_all > train.log
python ~/qe/ogcnn/analyze.py regression .          # summary.txt + plots
python ~/qe/ogcnn/OGCNN/predict.py model_best.pth.tar ~/qe/ogcnn/holdout   # blind test
```

Dataset creation (`make_ogcnn_dataset.py`, 7 s) and featurization
(`precompute_features.py`, 7 min with 12 cores) are already done; the per-structure
features are cached in `~/qe/ogcnn/spillage_all/_feature_cache/`. One training epoch
takes ~37 s on the RTX 4060, so a 100-epoch run is about an hour.

Small changes made to the OGCNN code (originals kept as `*.orig`): feature cache,
oxidation-state-safe element lookup (Materials Project CIFs like "Ti4+" crashed it),
fixed random seed, and `weights_only=False` for newer PyTorch.
