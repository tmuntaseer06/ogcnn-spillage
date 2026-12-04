#!/usr/bin/env python3
"""
Fill the OGCNN feature cache for a dataset folder in parallel, and drop any
structure whose featurization fails (Voronoi errors, unknown elements, ...).

Usage:  python precompute_features.py ROOT_DIR [NPROC]
Must be run from the OGCNN repo root (imports ogcnn.data), after patch_ogcnn.py.
Writes ROOT_DIR/_feature_cache/<id>.pt and, if any failed, rewrites
ROOT_DIR/id_prop.csv without them (original kept as id_prop_all.csv).
"""
import csv, os, sys, time, traceback, warnings
from multiprocessing import Pool
warnings.filterwarnings("ignore")

ROOT = sys.argv[1]
NPROC = int(sys.argv[2]) if len(sys.argv) > 2 else os.cpu_count()

_ds = None
def _init():
    global _ds
    from ogcnn.data import CIFData
    _ds = CIFData(ROOT)

def _work(i):
    cif_id = _ds.id_prop_data[i][0]
    if os.path.exists(os.path.join(_ds.cache_dir, str(cif_id) + ".pt")):
        return (cif_id, "cached", "")
    try:
        _ds[i]
        return (cif_id, "ok", "")
    except Exception as e:
        return (cif_id, "fail", f"{type(e).__name__}: {str(e)[:120]}")

def main():
    from ogcnn.data import CIFData
    ds = CIFData(ROOT)
    n = len(ds)
    print(f"{n} structures, {NPROC} processes", flush=True)
    t0 = time.time()
    results = []
    with Pool(NPROC, initializer=_init) as pool:
        for k, r in enumerate(pool.imap_unordered(_work, range(n), chunksize=8), 1):
            results.append(r)
            if k % 500 == 0 or k == n:
                print(f"  {k}/{n}  {time.time()-t0:.0f}s", flush=True)
    failed = [(c, m) for c, s, m in results if s == "fail"]
    print(f"done in {time.time()-t0:.0f}s: ok={sum(1 for _,s,_ in results if s=='ok')} "
          f"cached={sum(1 for _,s,_ in results if s=='cached')} failed={len(failed)}", flush=True)
    if failed:
        with open(os.path.join(ROOT, "failed_ids.txt"), "w") as f:
            for c, m in failed:
                f.write(f"{c}\t{m}\n")
        bad = {c for c, _ in failed}
        src = os.path.join(ROOT, "id_prop.csv")
        allf = os.path.join(ROOT, "id_prop_all.csv")
        if not os.path.exists(allf):
            os.rename(src, allf)
        rows = [r for r in csv.reader(open(allf)) if r and r[0] not in bad]
        with open(src, "w", newline="") as f:
            csv.writer(f).writerows(rows)
        print(f"rewrote id_prop.csv with {len(rows)} rows (dropped {len(bad)}); see failed_ids.txt", flush=True)
        for c, m in failed[:5]:
            print("   e.g.", c, m)

if __name__ == "__main__":
    main()
