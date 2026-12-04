"""Build an OGCNN prediction folder for Paul's Materials Project list.
Structures for MP ids that JARVIS also has are taken from JARVIS (no API key needed).
Writes ~/qe/ogcnn/mp_pred/{cifs/, status.csv, missing_ids.txt}."""
import csv, os, shutil
from jarvis.db.figshare import data
from jarvis.core.atoms import Atoms
B = os.path.expanduser("~/qe/ogcnn/mp_pred"); C = os.path.join(B, "cifs")
os.makedirs(C, exist_ok=True)
ids = [r[0].strip() for r in csv.reader(open(os.path.join(B, "paul_list.csv"), encoding="utf-8-sig")) if r]
def f(x):
    try: return float(x)
    except (TypeError, ValueError): return None
by_mp = {}
for e in data("dft_3d"):
    by_mp.setdefault(str(e.get("reference")), []).append(e)
test_ids = {r[0] for r in csv.reader(open(os.path.expanduser("~/qe/ogcnn/run_reg/test_results.csv"))) if r}
rows, missing, multi = [], [], 0
for m in ids:
    es = by_mp.get(m)
    if not es:
        missing.append(m); rows.append(dict(mp_id=m, source="need_MP_download")); continue
    if len(es) > 1: multi += 1
    es.sort(key=lambda e: (f(e.get("spillage")) is None, f(e.get("ehull")) or 0.0))
    e = es[0]
    Atoms.from_dict(e["atoms"]).write_cif(filename=os.path.join(C, m + ".cif"), with_spg_info=False)
    sp = f(e.get("spillage"))
    rows.append(dict(mp_id=m, source="JARVIS", jid=e["jid"], formula=e.get("formula"),
                     optb88vdw_gap=f(e.get("optb88vdw_bandgap")), mbj_gap=f(e.get("mbj_bandgap")),
                     jarvis_spillage=sp,
                     used_in_training=("no" if sp is None else ("test_split_only" if e["jid"] in test_ids else ("held_out" if e["jid"] == "JVASP-4053" else "yes")))))
with open(os.path.join(C, "id_prop.csv"), "w", newline="") as fh:
    csv.writer(fh).writerows([(r["mp_id"], 0) for r in rows if r["source"] == "JARVIS"])
shutil.copy(os.path.expanduser("~/qe/ogcnn/spillage_all/atom_init.json"), C)
cols = ["mp_id", "source", "jid", "formula", "optb88vdw_gap", "mbj_gap", "jarvis_spillage", "used_in_training"]
with open(os.path.join(B, "status.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(rows)
open(os.path.join(B, "missing_ids.txt"), "w").write("\n".join(missing) + "\n")
from collections import Counter
print("list:", len(ids), "| structure from JARVIS:", len(ids) - len(missing), "| need MP download:", len(missing), "| MP ids with >1 JARVIS entry:", multi)
print("used_in_training:", Counter(r.get("used_in_training") for r in rows if r["source"] == "JARVIS"))
g = [r for r in rows if r["source"] == "JARVIS" and r["optb88vdw_gap"] is not None]
print("JARVIS-covered with gap > 0:", sum(1 for r in g if r["optb88vdw_gap"] > 0), "of", len(g))
