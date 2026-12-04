"""Download Materials Project structures for the ids JARVIS does not cover.
Needs a free MP API key in the environment variable MP_API_KEY (or in ~/.mp_api_key).
Run in the mpapi env:  python ~/qe/ogcnn/download_mp.py      (safe to rerun, skips done ids)
Writes ~/qe/ogcnn/mp_pred/cifs_mp/<mp-id>.cif, mp_meta.csv, not_found.txt."""
import csv, os, sys, shutil
from mp_api.client import MPRester
B = os.path.expanduser("~/qe/ogcnn/mp_pred"); C = os.path.join(B, "cifs_mp")
os.makedirs(C, exist_ok=True)
key = os.environ.get("MP_API_KEY")
kf = os.path.expanduser("~/.mp_api_key")
if not key and os.path.exists(kf):
    key = open(kf).read().strip()
if not key:
    sys.exit("No API key. Get one at https://next-gen.materialsproject.org/api (free account), then run:\n"
             "   echo YOUR_KEY > ~/.mp_api_key && chmod 600 ~/.mp_api_key")
ids = [l.strip() for l in open(os.path.join(B, "missing_ids.txt")) if l.strip()]
todo = [i for i in ids if not os.path.exists(os.path.join(C, i + ".cif"))]
print(f"{len(ids)} ids need MP structures, {len(todo)} not downloaded yet", flush=True)
meta_f = os.path.join(B, "mp_meta.csv")
meta = {r["mp_id"]: r for r in csv.DictReader(open(meta_f))} if os.path.exists(meta_f) else {}
F = ["material_id", "structure", "formula_pretty", "band_gap"]
def chunks(x, n=200):
    for k in range(0, len(x), n): yield x[k:k + n]
def save(asked, d, how):
    d.structure.to(filename=os.path.join(C, asked + ".cif"))
    meta[asked] = dict(mp_id=asked, current_mp_id=str(d.material_id), how=how,
                       formula=getattr(d, "formula_pretty", "") or d.structure.composition.reduced_formula,
                       pbe_gap=getattr(d, "band_gap", "") if getattr(d, "band_gap", None) is not None else "")
with MPRester(key, mute_progress_bars=True) as mpr:
    # 1) ids that are still current Materials Project ids
    for k, ch in enumerate(chunks(todo), 1):
        for d in mpr.materials.summary.search(material_ids=ch, fields=F):
            if str(d.material_id) in ch: save(str(d.material_id), d, "summary")
        print(f"  summary batch {k}: {len(meta)} saved", flush=True)
    left = [i for i in todo if i not in meta]
    # 2) old ids that are now calculations (task ids) inside another material
    print(f"{len(left)} not found as current ids, trying them as old task ids", flush=True)
    for ch in chunks(left):
        try:
            for d in mpr.materials.search(task_ids=ch, fields=["material_id", "structure", "task_ids", "formula_pretty"]):
                for t in map(str, d.task_ids):
                    if t in ch and t not in meta: save(t, d, "old id is a task of " + str(d.material_id))
        except Exception as e:
            print("   task-id lookup failed:", type(e).__name__, str(e)[:150])
    # 3) deprecated materials (structure still stored)
    left = [i for i in todo if i not in meta]
    print(f"{len(left)} still missing, trying deprecated materials", flush=True)
    for ch in chunks(left):
        try:
            for d in mpr.materials.search(material_ids=ch, deprecated=True, fields=["material_id", "structure", "formula_pretty"]):
                if str(d.material_id) in ch and str(d.material_id) not in meta: save(str(d.material_id), d, "deprecated")
        except Exception as e:
            print("   deprecated lookup failed:", type(e).__name__, str(e)[:150])
with open(meta_f, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["mp_id", "current_mp_id", "how", "formula", "pbe_gap"]); w.writeheader()
    w.writerows(meta[i] for i in ids if i in meta)
nf = [i for i in ids if i not in meta]
open(os.path.join(B, "not_found.txt"), "w").write("\n".join(nf) + ("\n" if nf else ""))
with open(os.path.join(C, "id_prop.csv"), "w", newline="") as fh:
    csv.writer(fh).writerows([(i, 0) for i in ids if i in meta])
shutil.copy(os.path.expanduser("~/qe/ogcnn/spillage_all/atom_init.json"), C)
from collections import Counter
print(f"done: {len(meta)} of {len(ids)} structures saved, {len(nf)} not found (see not_found.txt)")
print(Counter(m["how"].split(" of ")[0] for m in meta.values()))
