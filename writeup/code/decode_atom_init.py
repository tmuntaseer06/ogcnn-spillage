"""Decode OGCNN/CGCNN atom_init.json (100 elements x 92 one-hot columns) into readable values.
Layout (CGCNN, Xie & Grossman PRL 2018, supplementary table): 9 properties, each split into bins."""
import json, os, sys, csv, math, numpy as np, warnings; warnings.filterwarnings("ignore")
from pymatgen.core import Element
v = json.load(open(os.path.expanduser("~/qe/ogcnn/spillage_all/atom_init.json")))
# name, number of bins, (low, high) of the binned range or None for categorical, natural-log scale?
LAYOUT = [("group", 19, None, False), ("period", 7, None, False),
          ("electronegativity", 10, (0.5, 4.0), False), ("covalent_radius_pm", 10, (25, 250), False),
          ("valence_electrons", 12, None, False), ("first_ionization_eV", 10, (1.3, 3.3), True),
          ("electron_affinity_eV", 10, (-3.0, 3.7), False), ("block", 4, None, False),
          ("atomic_volume_cm3_per_mol", 10, (1.5, 4.3), True)]
assert sum(n for _, n, _, _ in LAYOUT) == 92
rows = []; bad = 0
for z in range(1, 101):
    x = v[str(z)]; el = Element.from_Z(z); r = {"Z": z, "symbol": el.symbol}; c = 0
    for name, n, rng, lg in LAYOUT:
        seg = x[c:c + n]; c += n
        if sum(seg) == 0: r[name] = "N/A"; continue
        assert sum(seg) == 1, (z, name, seg)
        k = seg.index(1)
        if name == "group": r[name] = k            # bin 0 = lanthanides/actinides, bins 1-18 = groups 1-18
        elif name == "period": r[name] = k + 1
        elif name == "valence_electrons": r[name] = k + 1
        elif name == "block": r[name] = "spdf"[k]
        else:
            lo, hi = rng; w = (hi - lo) / n; a, b = lo + k * w, lo + (k + 1) * w
            if lg: a, b = math.exp(a), math.exp(b)   # bins are in natural log
            r[name] = f"{a:.3g} to {b:.3g}"
    rows.append(r)
    # cross-check a few against pymatgen
    try:
        if el.group <= 18 and not (el.is_lanthanoid or el.is_actinoid) and r["group"] != el.group: bad += 1; print("group mismatch", el, r["group"], el.group)
        if r["period"] != el.row: bad += 1; print("period mismatch", el, r["period"], el.row)
        X = el.X
        if r["electronegativity"] != "N/A" and not math.isnan(X):
            a, b = map(float, r["electronegativity"].split(" to "))
            if not (a - 1e-6 <= X <= b + 1e-6): bad += 1; print("X mismatch", el, X, r["electronegativity"])
        if r["block"] != el.block: bad += 1; print("block mismatch", el, r["block"], el.block)
    except Exception as e:
        pass
out = sys.argv[1]
with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["Z", "symbol"] + [n for n, *_ in LAYOUT]); w.writeheader(); w.writerows(rows)
print("mismatches vs pymatgen:", bad)
for r in rows:
    if r["symbol"] in ("H", "He", "Li", "Ne", "La", "Pb", "Bi"): print(r)
