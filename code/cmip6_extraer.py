"""Extrae de cada zip CMIP6 la serie diaria de la celda mas cercana a la cuenca Olivares.
Se usa la celda mas cercana y no el promedio del recuadro porque los modelos tienen distinto
numero de celdas dentro de la caja (ACCESS-CM2 se bajo con una caja mas chica), y promediar
cantidades distintas de celdas introduciria diferencias artificiales entre modelos.
Salida: cmip6_series.csv con columnas modelo, escenario, date, pr (mm/d), tas (C).
"""
import glob, os, re, zipfile, tempfile
import numpy as np, pandas as pd, xarray as xr

import os as _os
_here = _os.path.dirname(_os.path.abspath(__file__)) if "__file__" in globals() else _os.getcwd()
_os.chdir(_here)                      # run from anywhere: paths below are relative to this file
def _p(f):                            # a file of the repository's results/ folder, if not here
    return f if _os.path.exists(f) else _os.path.join("..", "results", f)
LAT0, LON0 = -33.27, 289.86   # basin centroid (lon in 0-360)
filas = []
zips = sorted(glob.glob("../CMIP6/*.zip"))
print(len(zips), "archivos")
for k, z in enumerate(zips, 1):
    base = os.path.basename(z)
    m = re.match(r"(pr|tas)_(.+?)_(historical|ssp\d_\d_\d)_(\d{4})_(\d{4})\.zip$", base)
    if not m:
        print("  name not recognized:", base); continue
    var, modelo, exp = m.group(1), m.group(2), m.group(3)
    with tempfile.TemporaryDirectory() as td:
        try:
            with zipfile.ZipFile(z) as f:
                ncs = [n for n in f.namelist() if n.endswith(".nc")]
                if not ncs:
                    print("  no .nc:", base); continue
                f.extract(ncs[0], td)
            d = xr.open_dataset(os.path.join(td, ncs[0]))
        except Exception as e:
            print("  error reading", base, str(e)[:80]); continue
        lon = d.lon.values % 360
        i = int(np.argmin(np.abs(d.lat.values - LAT0))); j = int(np.argmin(np.abs(lon - LON0)))
        s = d[var].isel(lat=i, lon=j).to_series()
        if var == "pr":
            s = s * 86400.0          # kg m-2 s-1 -> mm/d
        else:
            s = s - 273.15           # K -> C
        filas.append(pd.DataFrame({"modelo": modelo, "escenario": exp, "var": var,
                                   "date": pd.to_datetime([str(t)[:10] for t in s.index]),
                                   "valor": s.values}))
        d.close()
    if k % 100 == 0:
        print(" ", k)

df = pd.concat(filas)
w = df.pivot_table(index=["modelo", "escenario", "date"], columns="var", values="valor").reset_index()
w.to_csv("cmip6_series.csv", index=False)
print("\nmodels:", w.modelo.nunique(), "| filas:", len(w))
print(w.groupby(["escenario"]).date.agg(["min", "max", "count"]))
