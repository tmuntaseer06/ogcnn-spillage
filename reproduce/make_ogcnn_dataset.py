#!/usr/bin/env python3
"""
Build an OGCNN/CGCNN training folder from the JARVIS-DFT spillage data.

Creates:
    <out>/id_prop.csv          one line per material:  JVASP-id,label
    <out>/JVASP-xxxx.cif       one CIF per material
    <out>/atom_init.json       copied from the OGCNN repo (92-feature element table)

Usage:
    python3 make_ogcnn_dataset.py OUT_DIR [--task classification|regression]
                                          [--threshold 0.5] [--gapped-only]
                                          [--atom-init PATH]
"""
import argparse
import csv
import os
import shutil
import urllib.request

from jarvis.core.atoms import Atoms
from jarvis.db.figshare import data

ATOM_INIT_URL = ("https://raw.githubusercontent.com/RishikeshMagar/OGCNN/"
                 "Orbital-Graph-Convolutional-Neural-Network/data/sample-regression/atom_init.json")


def as_float(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--task", choices=["classification", "regression"], default="classification")
    ap.add_argument("--threshold", type=float, default=0.5, help="spillage cutoff for label 1")
    ap.add_argument("--gapped-only", action="store_true", help="keep only OptB88vdW gap > 0")
    ap.add_argument("--atom-init", default=None, help="local atom_init.json (else download)")
    a = ap.parse_args()

    os.makedirs(a.out, exist_ok=True)
    print("loading JARVIS dft_3d ...")
    entries = data("dft_3d")

    rows, skipped = [], 0
    for e in entries:
        sp = as_float(e.get("spillage"))
        if sp is None:
            continue
        gap = as_float(e.get("optb88vdw_bandgap"))
        if a.gapped_only and not (gap is not None and gap > 0):
            continue
        try:
            atoms = Atoms.from_dict(e["atoms"])
            atoms.write_cif(filename=os.path.join(a.out, f"{e['jid']}.cif"),
                            with_spg_info=False)   # avoids needing spglib
        except Exception as ex:  # a handful of odd structures
            skipped += 1
            continue
        label = (1 if sp > a.threshold else 0) if a.task == "classification" else sp
        rows.append((e["jid"], label))

    with open(os.path.join(a.out, "id_prop.csv"), "w", newline="") as f:
        csv.writer(f).writerows(rows)

    dst = os.path.join(a.out, "atom_init.json")
    if a.atom_init:
        shutil.copy(a.atom_init, dst)
    else:
        urllib.request.urlretrieve(ATOM_INIT_URL, dst)

    n1 = sum(1 for _, l in rows if l == 1) if a.task == "classification" else None
    print(f"wrote {len(rows)} CIFs + id_prop.csv to {a.out}  (skipped {skipped})")
    if n1 is not None:
        print(f"labels: {n1} positive (spillage > {a.threshold}), {len(rows) - n1} negative")


if __name__ == "__main__":
    main()
