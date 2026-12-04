"""Merge OGCNN predictions for Paul's list into mp_pred/predictions.csv and print a summary.
Uses the JARVIS-structure predictions and, if present, the MP-download predictions."""
import csv, os, numpy as np
B = os.path.expanduser("~/qe/ogcnn/mp_pred")
def load(name):
    p = os.path.join(B, name)
    return {r[0]: float(r[2]) for r in csv.reader(open(p)) if r} if os.path.exists(p) else {}
reg = {**load("pred_regression_mp.csv"), **load("pred_regression.csv")}
cls = {**load("pred_classification_mp.csv"), **load("pred_classification.csv")}
meta_p = os.path.join(B, "mp_meta.csv")
meta = {r["mp_id"]: r for r in csv.DictReader(open(meta_p))} if os.path.exists(meta_p) else {}
rows = list(csv.DictReader(open(os.path.join(B, "status.csv"))))
for r in rows:
    r.setdefault("pbe_gap_MP", "")
    if r["source"] == "need_MP_download" and r["mp_id"] in meta:
        m = meta[r["mp_id"]]
        r["source"] = "MP (" + m["how"] + ")"; r["formula"] = m["formula"]; r["pbe_gap_MP"] = m["pbe_gap"]
        r["used_in_training"] = "no"
    r["pred_spillage"] = f"{reg[r['mp_id']]:.3f}" if r["mp_id"] in reg else ""
    r["prob_spillage_gt_0.5"] = f"{cls[r['mp_id']]:.3f}" if r["mp_id"] in cls else ""
cols = ["mp_id", "source", "jid", "formula", "optb88vdw_gap", "mbj_gap", "pbe_gap_MP", "jarvis_spillage",
        "used_in_training", "pred_spillage", "prob_spillage_gt_0.5"]
with open(os.path.join(B, "predictions.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore"); w.writeheader(); w.writerows(rows)
have = [r for r in rows if r["pred_spillage"]]
print(f"predicted: {len(have)} of {len(rows)}   (from JARVIS structures {len(load('pred_regression.csv'))}, from MP download {len(load('pred_regression_mp.csv'))})")
t = [r for r in have if r["used_in_training"] == "test_split_only"]
if t:
    y = np.array([float(r["jarvis_spillage"]) for r in t]); p = np.array([float(r["pred_spillage"]) for r in t])
    print(f"sanity check on {len(t)} list materials from our test split: MAE {np.mean(np.abs(y - p)):.3f}")
new = [r for r in have if r["used_in_training"] == "no"]
ps = np.array([float(r["pred_spillage"]) for r in new]); pr = np.array([float(r["prob_spillage_gt_0.5"]) for r in new])
print(f"new materials (no DFT spillage anywhere): {len(new)}")
print(f"   predicted spillage > 0.5: {(ps > 0.5).sum()}   classifier prob > 0.5: {(pr > 0.5).sum()}   both: {((ps > 0.5) & (pr > 0.5)).sum()}")
def gap(r):
    for k in ("optb88vdw_gap", "pbe_gap_MP"):
        if r.get(k) not in ("", None): return float(r[k])
    return None
g = [r for r in new if gap(r) is not None and gap(r) > 0]
gs = [r for r in g if float(r["pred_spillage"]) > 0.5 and float(r["prob_spillage_gt_0.5"]) > 0.5]
print(f"   with a band gap > 0: {len(g)};  of those flagged by both models: {len(gs)}")
print("   top 15 gapped candidates by predicted spillage:")
for r in sorted(gs, key=lambda r: -float(r["pred_spillage"]))[:15]:
    print(f"     {r['mp_id']:>11} {r['jid'] or '-':>12} {r['formula']:<14} gap {gap(r):.3f} eV  pred {r['pred_spillage']}  prob {r['prob_spillage_gt_0.5']}")
bm = [r for r in rows if r["jid"] == "JVASP-4053"]
if bm: print("BaMg2Bi2:", {k: bm[0][k] for k in ("mp_id", "jarvis_spillage", "pred_spillage", "prob_spillage_gt_0.5")})
