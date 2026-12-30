# Rebuilds geod/gl_hielo.shp: the model ice layer is the public inventory rasterized to
# the basin grid (29 m) and re-polygonized, one feature per inventory glacier with its
# attributes kept (ESP_MED, NOM_GLA and the rest are used downstream). Gives 74.5 km2.
import os as _os
import geopandas as gpd, numpy as np, pandas as pd, rasterio
from rasterio.features import rasterize, shapes
from shapely.geometry import shape

_here = _os.path.dirname(_os.path.abspath(__file__)) if "__file__" in globals() else _os.getcwd()
U = _os.path.abspath(_os.path.join(_here, "..")) + _os.sep

inv = gpd.read_file(U + "input_data/study_area/glaciares_cuenca.shp")
# Bare ice: rock glaciers are excluded, since the model does not melt them.
inv = inv[inv["CLASIFICA"] != "GLACIAR ROCOSO"].reset_index(drop=True)
with rasterio.open(U + "model_setup/basin_05706001.tif") as b:
    tr, W, H, crs = b.transform, b.width, b.height, b.crs
    basin = b.read(1) != b.nodata if b.nodata is not None else b.read(1) > 0
    px = abs(tr.a)
print("grilla: %dx%d, pixel %.1f m, crs %s" % (W, H, px, crs))

inv = inv.to_crs(crs)
inv["fid"] = np.arange(1, len(inv) + 1, dtype="int32")
print("inventario: %.1f km2 en %d cuerpos" % (inv.area.sum() / 1e6, len(inv)))

# Each glacier keeps its own value, so identity survives the rasterization.
ras = rasterize(((g, int(i)) for g, i in zip(inv.geometry, inv.fid)),
                out_shape=(H, W), transform=tr, fill=0, dtype="int32")
ras = np.where(basin, ras, 0)
print("ice cells: %d -> %.2f km2" % ((ras > 0).sum(), (ras > 0).sum() * px * px / 1e6))

recs = [(int(v), shape(s)) for s, v in shapes(ras, mask=ras > 0, transform=tr, connectivity=8) if v > 0]
gl = gpd.GeoDataFrame({"fid": [r[0] for r in recs]},
                      geometry=[r[1] for r in recs], crs=crs)
gl = gl.dissolve(by="fid", as_index=False)
gl = gl.merge(inv.drop(columns="geometry"), on="fid", how="left")
print("poligonizado: %.1f km2 en %d cuerpos" % (gl.area.sum() / 1e6, len(gl)))
missing = [c for c in ("ESP_MED", "NOM_GLA", "CLASIFICA") if c not in gl.columns]
if missing:
    raise SystemExit("faltan columnas del inventario: %s" % missing)
_os.makedirs(_os.path.join(_here, "geod"), exist_ok=True)
gl.to_file(_os.path.join(_here, "geod", "gl_hielo.shp"))
print("ok: %d columnas conservadas" % len(gl.columns))
