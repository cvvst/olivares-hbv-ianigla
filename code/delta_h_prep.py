"""Tabla a nivel de pixel para el modulo Delta-h (Huss et al. 2010).

Para cada pixel de hielo del inventario DGA (sin glaciares rocosos, el mismo shapefile
usado para el balance geodesico): glaciar, banda de elevacion, elevacion y espesor.

ESPESOR, regla hibrida y por que:
  - Millan et al. (2022) es un campo de espesor derivado de velocidades e inversion de
    flujo, pero solo cubre el 44 % del area del inventario DGA: usa contornos RGI, que
    omiten glaciares chicos y partes cubiertas por detritos, y tiene sin-dato donde la
    velocidad no es confiable. Donde existe, se usa Millan.
  - Donde no existe, se usa el espesor medio del propio glaciar del inventario DGA
    (ESP_MED, escalamiento de Chen & Ohmura 1990), que es especifico de ese glaciar.
  - Las dos fuentes concuerdan al 12 % ponderado por area (Millan/DGA = 0,88), aunque
    glaciar por glaciar la correlacion es baja (r = 0,13): Millan es ruidoso en glaciares
    chicos. La diferencia se declara como incertidumbre de volumen del modulo.

Salidas: px_hielo.npz, glaciares_clase.csv
"""
import numpy as np, pandas as pd, rasterio, geopandas as gpd
from rasterio.warp import reproject, Resampling
from rasterio.features import rasterize

import os as _os
_here = _os.path.dirname(_os.path.abspath(__file__)) if "__file__" in globals() else _os.getcwd()
_os.chdir(_here)                      # run from anywhere: paths below are relative to this file
def _p(f):                            # a file of the repository's results/ folder, if not here
    return f if _os.path.exists(f) else _os.path.join("..", "results", f)
U = "../"                     # repository root (cwd set above)

with rasterio.open(U + 'model_setup/basin_05706001.tif') as b:
    bandas = b.read(1)
    bandas = np.where(bandas == b.nodata, 0, bandas).astype(np.int16)
    tr, crs, shape = b.transform, b.crs, bandas.shape
    px_area_km2 = abs(tr.a * tr.e) / 1e6
    esp = np.zeros(shape, dtype='float32')
    with rasterio.open(U + 'ice_thickness/espesor_olivares.tif') as t:
        reproject(rasterio.band(t, 1), esp, dst_transform=tr, dst_crs=crs,
                  resampling=Resampling.nearest, src_nodata=0, dst_nodata=0)

g = gpd.read_file('geod/gl_hielo.shp').to_crs(crs).reset_index(drop=True)
g['gid'] = np.arange(1, len(g) + 1)
g['area_km2'] = g.geometry.area / 1e6
g['clase'] = np.where(g.area_km2 > 20, 'grande', np.where(g.area_km2 >= 5, 'media', 'chica'))

gid_ras = rasterize([(gm, int(i)) for gm, i in zip(g.geometry, g.gid)],
                    out_shape=shape, transform=tr, fill=0, dtype='int32')

bas = pd.read_csv('basin_05706001_sin_rocosos.csv')
zmap = np.zeros(shape, dtype='float32')
for k_, v in zip(bas.elev_band.astype(int), bas.mean_elev.astype(float)):
    zmap[bandas == k_] = v

k = (gid_ras > 0) & (bandas > 0)
gid = gid_ras[k].astype(np.int32)
banda = bandas[k].astype(np.int16)
z = zmap[k].astype(np.float32)
h = esp[k].astype(np.float32)

espmed = dict(zip(g.gid, g.ESP_MED))
falta = h <= 0
h[falta] = np.array([espmed[i] for i in gid[falta]], dtype='float32')

area = k.sum() * px_area_km2
vol = (h.astype(float) * px_area_km2 * 1e6).sum() / 1e9
print('pixeles de hielo %d | area %.1f km2' % (k.sum(), area))
print('espesor de Millan en %.0f %% de los pixeles; el resto con ESP_MED del inventario'
      % (100 * (~falta).mean()))
print('espesor medio %.1f m | volumen hibrido %.3f km3' % (1000 * vol / area, vol))
print('  solo Millan donde existe: %.1f m' % h[~falta].mean())
print('  solo inventario DGA:      %.3f km3' % g.VOL_KM3.sum())
print('  equivalente en agua (rho 850): %.2f km3 = %.1f m sobre 543 km2'
      % (0.85 * vol, 0.85 * vol * 1e9 / 543e6))

print('\nClases de tamano (Huss et al. 2010, Tabla 1):')
r = g.groupby('clase').agg(n=('gid', 'size'), area_km2=('area_km2', 'sum'))
r['pct_area'] = 100 * r.area_km2 / g.area_km2.sum()
print(r.round(1).to_string())

np.savez_compressed('px_hielo.npz', gid=gid, banda=banda, z=z, h=h,
                    px_area_km2=px_area_km2, millan=(~falta))
g.drop(columns='geometry').to_csv('glaciares_clase.csv', index=False)
