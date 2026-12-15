# Rebuilds geod/gl_hielo.shp: the model ice layer is the public inventory rasterized to
# the basin grid (29 m) and re-polygonized. Gives 74.5 km2, the figure the paper reports.
import geopandas as gpd, numpy as np, rasterio
from rasterio.features import rasterize, shapes
from shapely.geometry import shape

U = "../../"                     # repository root; run from entrega/6_codigo
inv = gpd.read_file(U + "_datos_entrada/Area_Estudio/glaciares_cuenca.shp")
# Bare ice: rock glaciers are excluded, since the model does not melt them.
inv = inv[inv["CLASIFICA"] != "GLACIAR ROCOSO"]
with rasterio.open(U + "Ultima_VERSION/Olivares/Entradas/basin_05706001.tif") as b:
    tr, W, H, crs = b.transform, b.width, b.height, b.crs
    basin = b.read(1) != b.nodata if b.nodata is not None else b.read(1) > 0
    px = abs(tr.a)
print("grilla: %dx%d, pixel %.1f m, crs %s" % (W, H, px, crs))
print("inventario: %.1f km2 en %d cuerpos" % (inv.to_crs(crs).area.sum()/1e6, len(inv)))

m = rasterize(((g, 1) for g in inv.to_crs(crs).geometry), out_shape=(H, W),
              transform=tr, fill=0, dtype="uint8") == 1
m &= basin
print("ice cells: %d -> %.2f km2" % (m.sum(), m.sum()*px*px/1e6))

pol = [shape(s) for s, v in shapes(m.astype("uint8"), mask=m, transform=tr, connectivity=8) if v == 1]
gl = gpd.GeoDataFrame(geometry=pol, crs=crs).dissolve().explode(index_parts=False).reset_index(drop=True)
print("poligonizado: %.1f km2 en %d cuerpos" % (gl.area.sum()/1e6, len(gl)))
gl.to_file("geod/gl_hielo.shp")
