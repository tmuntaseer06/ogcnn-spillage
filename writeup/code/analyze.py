"""Summarize an OGCNN run: python analyze.py regression|classification [run_dir]"""
import sys, os, csv, re, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from sklearn.metrics import roc_auc_score, r2_score, accuracy_score, precision_score, recall_score, confusion_matrix
from scipy.stats import pearsonr, spearmanr
task = sys.argv[1]; run = sys.argv[2] if len(sys.argv) > 2 else "."
rows = [r for r in csv.reader(open(os.path.join(run, "test_results.csv"))) if r]
ids = [r[0] for r in rows]; y = np.array([float(r[1]) for r in rows]); p = np.array([float(r[2]) for r in rows])
out = [f"run: {os.path.abspath(run)}  task: {task}  test set size: {len(y)}"]
# learning curve from train.log
val = [float(m.group(1)) for m in re.finditer(r"^ \* (?:MAE|AUC) ([0-9.]+)", open(os.path.join(run, "train.log")).read(), re.M)]
if val:
    plt.figure(figsize=(5, 3.5)); plt.plot(range(1, len(val)+1), val, "-o", ms=3)
    plt.xlabel("epoch"); plt.ylabel("validation " + ("MAE" if task == "regression" else "AUC")); plt.grid(alpha=.3); plt.tight_layout()
    plt.savefig(os.path.join(run, "learning_curve.png"), dpi=150); plt.close()
    best = min(val) if task == "regression" else max(val)
    out.append(f"epochs run: {len(val)}   best validation {'MAE' if task=='regression' else 'AUC'}: {best:.4f} (epoch {val.index(best)+1})")
if task == "regression":
    mae = np.mean(np.abs(y - p)); mad = np.mean(np.abs(y - y.mean())); rmse = np.sqrt(np.mean((y - p)**2))
    out += [f"test MAE  = {mae:.4f}", f"test MAD baseline (predict the mean) = {mad:.4f}   MAD/MAE = {mad/mae:.2f}",
            f"test RMSE = {rmse:.4f}", f"R2 = {r2_score(y, p):.3f}   Pearson r = {pearsonr(y, p)[0]:.3f}   Spearman rho = {spearmanr(y, p)[0]:.3f}",
            f"ALIGNN paper reference MAEs on this target: MAD 0.52, CFID 0.39, CGCNN 0.40, ALIGNN 0.35"]
    yb = (y > 0.5).astype(int)
    if 0 < yb.sum() < len(yb):
        pb = (p > 0.5).astype(int)
        out += [f"--- using the regression output as a classifier at spillage > 0.5 ---",
                f"ROC AUC = {roc_auc_score(yb, p):.3f}   accuracy = {accuracy_score(yb, pb):.3f}   precision = {precision_score(yb, pb):.3f}   recall = {recall_score(yb, pb):.3f}",
                f"confusion [[TN FP][FN TP]] = {confusion_matrix(yb, pb).tolist()}   positives in test: {yb.sum()}/{len(yb)}"]
    plt.figure(figsize=(4.8, 4.8)); lim = [0, max(y.max(), p.max()) * 1.05]
    plt.scatter(y, p, s=6, alpha=.4); plt.plot(lim, lim, "k--", lw=1)
    plt.xlabel("DFT spillage (JARVIS)"); plt.ylabel("OGCNN predicted spillage"); plt.title(f"test set, n={len(y)}, MAE={mae:.3f}")
    plt.xlim(lim); plt.ylim(lim); plt.grid(alpha=.3); plt.tight_layout(); plt.savefig(os.path.join(run, "pred_vs_actual.png"), dpi=150); plt.close()
else:
    yb = y.astype(int); pb = (p > 0.5).astype(int)
    out += [f"ROC AUC = {roc_auc_score(yb, p):.3f}   accuracy = {accuracy_score(yb, pb):.3f}   precision = {precision_score(yb, pb):.3f}   recall = {recall_score(yb, pb):.3f}",
            f"confusion [[TN FP][FN TP]] = {confusion_matrix(yb, pb).tolist()}   positives in test: {yb.sum()}/{len(yb)}",
            f"Choudhary 2021 (CFID + gradient boosting) reference: ROC AUC 0.81 at threshold 0.5"]
    from sklearn.metrics import roc_curve
    fpr, tpr, _ = roc_curve(yb, p)
    plt.figure(figsize=(4.8, 4.8)); plt.plot(fpr, tpr); plt.plot([0, 1], [0, 1], "k--", lw=1)
    plt.xlabel("false positive rate"); plt.ylabel("true positive rate"); plt.title(f"ROC, AUC={roc_auc_score(yb, p):.3f}")
    plt.grid(alpha=.3); plt.tight_layout(); plt.savefig(os.path.join(run, "roc.png"), dpi=150); plt.close()
open(os.path.join(run, "summary.txt"), "w").write("\n".join(out) + "\n"); print("\n".join(out))
