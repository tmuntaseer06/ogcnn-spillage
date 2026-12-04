"""Rank topological-insulator candidates from mp_pred/predictions.csv with simple physics filters.
Keeps new materials (no DFT spillage anywhere) with 0 < band gap <= 0.5 eV that both models flag,
and flags them: no element with Z >= 50 (spin-orbit coupling too weak for a topological gap),
f-electron elements (lanthanides/actinides; all uranium training data are metals), or an element
seen in fewer than 20 training structures. trust = ok only if none of these apply."""
import csv, os
from collections import Counter
from pymatgen.core import Composition
B = os.path.expanduser("~/qe/ogcnn/mp_pred"); D = os.path.expanduser("~/qe/ogcnn/spillage_all")
train_ids = [r[0] for r in csv.reader(open(os.path.join(D, "id_prop_regression.csv"))) if r]
cnt = Counter()
for i in train_ids:
    els = set()
    for line in open(os.path.join(D, i + ".cif")):
        if line.startswith("_chemical_formula_sum"):
            els = {str(e) for e in Composition(line.split(None, 1)[1].strip().strip("'\"")).elements}; break
    cnt.update(els)
rows = list(csv.DictReader(open(os.path.join(B, "predictions.csv"))))
def gap(r):
    for k in ("optb88vdw_gap", "pbe_gap_MP"):
        if r.get(k) not in ("", None): return float(r[k])
    return None
out = []
for r in rows:
    if r["used_in_training"] != "no" or not r["pred_spillage"]: continue
    g = gap(r)
    if g is None or not (0 < g <= 0.5): continue
    if float(r["pred_spillage"]) <= 0.5 or float(r["prob_spillage_gt_0.5"]) <= 0.5: continue
    els = [str(e) for e in Composition(r["formula"]).elements]
    E = Composition(r["formula"]).elements
    flags = []
    if max(e.Z for e in E) < 50: flags.append("no heavy element")
    fel = [str(e) for e in E if e.is_lanthanoid or e.is_actinoid]
    if fel: flags.append("f-electron " + "/".join(fel))
    rare = [f"{e}({cnt[e]})" for e in els if cnt[e] < 20]
    if rare: flags.append("rarely seen " + " ".join(rare))
    out.append(dict(mp_id=r["mp_id"], jid=r["jid"], formula=r["formula"], gap_eV=f"{g:.3f}",
                    pred_spillage=r["pred_spillage"], prob=r["prob_spillage_gt_0.5"],
                    flags="; ".join(flags), trust="low" if flags else "ok"))
out.sort(key=lambda r: (r["trust"] != "ok", -float(r["pred_spillage"])))
with open(os.path.join(B, "candidates.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
ok = [r for r in out if r["trust"] == "ok"]
print(f"candidates (new, 0 < gap <= 0.5 eV, both models flag): {len(out)}, of which pass all flags: {len(ok)}")
print("all trusted candidates:")
for r in ok:
    print(f"  {r['mp_id']:>11} {r['jid']:>12} {r['formula']:<14} gap {r['gap_eV']} eV  pred {r['pred_spillage']}  prob {r['prob']}")
print("training coverage of a few elements:", {e: cnt[e] for e in ["C", "U", "Bi", "Sb", "Te", "Se", "Sn", "Pb", "Hg", "Tl", "La", "Ir"]})
low = [r for r in out if r["trust"] != "ok"]
print("flag counts:", Counter(f.split(" ")[0] + " " + f.split(" ")[1] for r in low for f in r["flags"].split("; ")))
