"""Predict spillage (or P(spillage>0.5)) for every CIF in a folder with a trained OGCNN model.
usage: python predict_dir.py MODEL.pth.tar CIF_DIR OUT.csv
CIF_DIR needs atom_init.json and id_prop.csv (targets may be dummy zeros). No metrics, works for 1 structure."""
import sys, csv, warnings; warnings.filterwarnings("ignore")
import os; sys.path.insert(0, os.path.expanduser("~/qe/ogcnn/OGCNN"))
import torch
from torch.utils.data import DataLoader
from ogcnn.data import CIFData, collate_pool
from ogcnn.model import OrbitalCrystalGraphConvNet
model_path, cif_dir, out_csv = sys.argv[1:4]
ck = torch.load(model_path, map_location="cpu", weights_only=False)
a = ck["args"]; task = a["task"]
ds = CIFData(cif_dir)
(feat, nbr, _), _, _ = ds[0]
ofm = int(feat[1].shape[0] / feat[0].shape[0]); hot_len = feat[1].shape[1] * ofm
model = OrbitalCrystalGraphConvNet(feat[0].shape[-1] + hot_len, nbr.shape[-1], hot_len,
        atom_fea_len=a["atom_fea_len"], hot_fea_len=a["hot_fea_len"], n_conv=a["n_conv"],
        h_fea_len=a["h_fea_len"], n_h=a["n_h"], classification=(task == "classification"))
model.load_state_dict(ck["state_dict"]); model.eval()
mean, std = ck["normalizer"]["mean"], ck["normalizer"]["std"]
rows = []
with torch.no_grad():
    for inp, target, ids in DataLoader(ds, batch_size=64, shuffle=False, collate_fn=collate_pool):
        x = torch.cat((inp[0][0], inp[0][1].reshape(-1, hot_len)), dim=1)
        out = model(x, inp[1], inp[2], inp[3])
        pred = torch.exp(out)[:, 1] if task == "classification" else out.view(-1) * std + mean
        rows += list(zip(ids, target.view(-1).tolist(), pred.tolist()))
with open(out_csv, "w", newline="") as f: csv.writer(f).writerows(rows)
print(f"{task} model (epoch {ck['epoch']}): {len(rows)} predictions -> {out_csv}")
for r in rows[:10]: print("  ", r[0], "target", round(r[1], 4), "pred", round(r[2], 4))
