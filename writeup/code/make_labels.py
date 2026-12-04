"""Build id_prop_regression.csv / id_prop_classification.csv for the JARVIS spillage
set from the JARVIS dft_3d database, keeping only ids that featurized OK, and
hold BaMg2Bi2 (JVASP-4053) out into ~/qe/ogcnn/holdout/ for a blind test."""
import csv, os, shutil
from jarvis.db.figshare import data
D = os.path.expanduser("~/qe/ogcnn/spillage_all")
H = os.path.expanduser("~/qe/ogcnn/holdout")
HOLD = "JVASP-4053"
ok_ids = [r[0] for r in csv.reader(open(os.path.join(D, "id_prop.csv"))) if r]
ok = set(ok_ids)
sp = {}
for e in data("dft_3d"):
    if e["jid"] in ok:
        try: sp[e["jid"]] = float(e["spillage"])
        except (TypeError, ValueError): pass
missing = [i for i in ok_ids if i not in sp]
print("ids in id_prop:", len(ok_ids), " with spillage:", len(sp), " missing:", len(missing))
reg = [(i, sp[i]) for i in ok_ids if i in sp and i != HOLD]
cls = [(i, 1 if sp[i] > 0.5 else 0) for i in ok_ids if i in sp and i != HOLD]
with open(os.path.join(D, "id_prop_regression.csv"), "w", newline="") as f: csv.writer(f).writerows(reg)
with open(os.path.join(D, "id_prop_classification.csv"), "w", newline="") as f: csv.writer(f).writerows(cls)
os.makedirs(H, exist_ok=True)
shutil.copy(os.path.join(D, HOLD + ".cif"), H)
shutil.copy(os.path.join(D, "atom_init.json"), H)
with open(os.path.join(H, "id_prop.csv"), "w", newline="") as f: csv.writer(f).writerows([(HOLD, sp[HOLD])])
print("regression rows:", len(reg), " classification rows:", len(cls), " positives:", sum(c for _, c in cls))
print("holdout:", HOLD, sp[HOLD])
