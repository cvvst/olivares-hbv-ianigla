"""Summarizes a COSIPY run on Olivares Alfa into 100 m elevation bands.
Reads one variable at a time in small time chunks, saving progress to .npz, so as not to
exhaust memory and to be able to resume if interrupted.
Usage: python3 resumir.py <file.nc> <output.csv>
"""
import os, sys
import numpy as np, xarray as xr, pandas as pd

ent, sal = sys.argv[1], sys.argv[2]
tmp = sal + ".parcial.npz"
VARS = ["MB", "SNOWFALL", "RAIN", "SUBLIMATION", "surfM", "subM"]
d = xr.open_dataset(ent)
msk = np.asarray(d.MASK.values) == 1
hgt = np.asarray(d.HGT.values)
n = d.sizes["time"]
hecho = dict(np.load(tmp)) if os.path.exists(tmp) else {}
for v in VARS:
    if v in hecho:
        continue
    tot = np.zeros(hgt.shape)
    for i in range(0, n, 400):
        tot += np.nan_to_num(d[v].isel(time=slice(i, i + 400)).values.astype("float32")).sum(axis=0)
    hecho[v] = tot
    np.savez(tmp, **hecho)
    print("  ", v, "ok", flush=True)

banda = (np.floor(hgt / 100) * 100).astype(float)
for v in VARS:                      # RAIN is already in mm; the rest in m w.e.
    if v != "RAIN":
        hecho[v] = hecho[v] * 1000.0
filas = []
for b in np.unique(banda[msk]):
    k = msk & (banda == b)
    f = {"banda_m": int(b), "n_celdas": int(k.sum())}
    f.update({v: float(np.nanmean(hecho[v][k])) for v in VARS})
    filas.append(f)
t = pd.DataFrame(filas).sort_values("banda_m")
g = {"banda_m": -1, "n_celdas": int(msk.sum())}
g.update({v: float(np.nanmean(hecho[v][msk])) for v in VARS})
t = pd.concat([pd.DataFrame([g]), t])
t.insert(0, "archivo", os.path.basename(ent))
t.to_csv(sal, index=False)
os.replace(tmp, tmp + ".usado")
print("done:", sal, "| bandas:", len(t) - 1, "| MB medio glaciar %.0f mm w.e." % g["MB"])
