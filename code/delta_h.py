"""Variable glacier area: Delta-h parameterization of Huss et al. (2010).

Solves glacier retreat pixel by pixel (29 m) and per glacier, using the Delta-h curve of
each size class. A pixel is deglaciated when its thickness reaches zero. The 1955 state is
reconstructed by growing each glacier downslope to the 111 km2 that Ayala et al. (2020)
report for this sub-basin. See the README for the curve coefficients and the caveats.
"""
import numpy as np, pandas as pd, rasterio
from rasterio.features import rasterize
from scipy.ndimage import binary_dilation
import geopandas as gpd

import os as _os
_here = _os.path.dirname(_os.path.abspath(__file__)) if "__file__" in globals() else _os.getcwd()
_os.chdir(_here)                      # run from anywhere: paths below are relative to this file
def _p(f):                            # a file of the repository's results/ folder, if not here
    return f if _os.path.exists(f) else _os.path.join("..", "results", f)
A_1955 = 111.0          # km2, Ayala et al. (2020), Tabla 4, subcuenca Olivares
ALFA_1955_OBS = 16.7    # km2, Malmros et al. (2016), for validation only

COEF = {'grande': (-0.02, 0.12, 0.00, 6),
        'media':  (-0.05, 0.19, 0.01, 4),
        'chica':  (-0.30, 0.60, 0.09, 2)}


def dh_norm(hr, clase):
    a, b, c, gm = COEF[clase]
    return np.clip((hr + a) ** gm + b * (hr + a) + c, 0, None)


# ---------------------------------------------------------------- pixel data
d = np.load('px_hielo.npz')
gid, banda, z, h0 = d['gid'], d['banda'], d['z'], d['h'].astype(float)
PA = float(d['px_area_km2'])
gl = pd.read_csv('glaciares_clase.csv').set_index('gid')
clase = gl.clase.to_dict()

# hr per pixel, using the elevation range of its own glacier
hr = np.zeros_like(z, dtype=float)
for i in np.unique(gid):
    m = gid == i
    zz = z[m]
    rg = zz.max() - zz.min()
    hr[m] = 1.0 if rg == 0 else (zz.max() - zz) / rg

dhn = np.array([dh_norm(hr[j], clase[gid[j]]) for j in range(len(gid))])

print('Area actual (inventario publico, levantado 2019-2020): %.1f km2 | volumen %.3f km3'
      % (len(gid) * PA, (h0 * PA * 1e6).sum() / 1e9))

# ------------------------------------------------- potential ring (1955 state)
U = "../"                     # repository root (cwd set above)
with rasterio.open(U + 'model_setup/basin_05706001.tif') as b:
    bb = b.read(1)
    bandas_r = np.where(bb == b.nodata, 0, bb).astype(np.int16)
    tr, crs, shape = b.transform, b.crs, bandas_r.shape
g = gpd.read_file('geod/gl_hielo.shp').to_crs(crs).reset_index(drop=True)
g['gid'] = np.arange(1, len(g) + 1)
gid_ras = rasterize([(gm, int(i)) for gm, i in zip(g.geometry, g.gid)],
                    out_shape=shape, transform=tr, fill=0, dtype='int32')
bas = pd.read_csv('basin_05706001_sin_rocosos.csv')
zmap = np.zeros(shape, dtype='float32')
for k_, v in zip(bas.elev_band.astype(int), bas.mean_elev.astype(float)):
    zmap[bandas_r == k_] = v

libre = (bandas_r > 0) & (gid_ras == 0)       # inside the basin, ice-free today
falta_total = A_1955 - len(gid) * PA
print('\nReconstruccion de 1955: faltan %.1f km2 (%.0f %% mas que hoy)'
      % (falta_total, 100 * falta_total / (len(gid) * PA)))

# --- ring allocation: the SAME rule used by the dynamics ----------------------
# The ring is allocated in proportion to glacier area, the same rule the dynamics use.
# Malmros et al. (2016) for 1955 and the annual outlines for 2016-2021 are therefore
# INDEPENDENT VALIDATION rather than constraints. Both show the same thing: Olivares
# Alfa retreats about twice as fast as the module can produce, because Delta-h allocates
# in proportion to area and Alfa is anomalous.
g_m = g.to_crs(32719)
ga = g_m[g_m.NOM_GLA == 'OLIVARES ALFA'].iloc[0]
dist = g_m.geometry.distance(ga.geometry) / 1000
COMPLEJO = set(g.gid[(dist < 1.1) & (g_m.NOM_GLA.isin(['OLIVARES ALFA', 'S/N']))])
a_comp_hoy = sum((gid == i).sum() for i in COMPLEJO) * PA
print('complejo Alfa hoy: %.2f km2 en %d unidades (Malmros 2013: 6,2 km2)'
      % (a_comp_hoy, len(COMPLEJO)))

area_g = pd.Series(np.ones(len(gid))).groupby(gid).sum() * PA
peso = area_g / area_g.sum()

ring_gid, ring_banda, ring_z, ring_hr = [], [], [], []
ocupado = gid_ras > 0
for i in np.unique(gid):
    objetivo = falta_total * peso[i]
    n_obj = int(round(objetivo / PA))
    if n_obj <= 0:
        continue
    m = gid_ras == i
    zz_max = zmap[m].max()
    zz_min = zmap[m].min()
    rg = zz_max - zz_min
    tomados = np.zeros(shape, dtype=bool)
    actual = m.copy()
    for _ in range(60):
        cand = binary_dilation(actual | tomados) & libre & ~ocupado & ~tomados
        if not cand.any():
            break
        ys, xs = np.where(cand)
        # the front advances downslope: the lowest pixels are taken first
        orden = np.argsort(zmap[ys, xs])
        falta_n = n_obj - tomados.sum()
        sel = orden[:falta_n]
        tomados[ys[sel], xs[sel]] = True
        if tomados.sum() >= n_obj:
            break
    ocupado |= tomados
    ys, xs = np.where(tomados)
    zt = zmap[ys, xs]
    ring_gid.append(np.full(len(zt), i, dtype=np.int32))
    ring_banda.append(bandas_r[ys, xs].astype(np.int16))
    ring_z.append(zt.astype(np.float32))
    # hr of the ring, with the range extended to the new front
    nz_min = min(zz_min, zt.min() if len(zt) else zz_min)
    ring_hr.append((zz_max - zt) / max(zz_max - nz_min, 1.0))

gid_r = np.concatenate(ring_gid); banda_r = np.concatenate(ring_banda)
z_r = np.concatenate(ring_z); hr_r = np.concatenate(ring_hr)
print('anillo reconstruido: %.1f km2 en %d glaciares' % (len(gid_r) * PA, len(ring_gid)))

# 1955 state = present ice (thicker) plus the ring. Thickness is set with the same
# curve: the extra volume is distributed according to dh_norm.
GID = np.concatenate([gid, gid_r])
BANDA = np.concatenate([banda, banda_r])
Z = np.concatenate([z, z_r])
HR = np.concatenate([hr, hr_r])
DHN = np.concatenate([dhn, np.array([dh_norm(hr_r[j], clase[gid_r[j]])
                                     for j in range(len(gid_r))])])
H_HOY = np.concatenate([h0, np.zeros(len(gid_r))])

# thickening factor per glacier, so that the ring thickness at the front matches
# what the curve assigns there.
# NOTE: imposing that closure makes Fs negative, so it is clipped at zero. All the
# volume loss of the period is then attributed to the frontal ring. This is the extreme
# case consistent with Delta-h, and it leaves the modelled volume of the inventory year
# 7.6 % below the field of Millan et al. (2022). The module is anchored on AREA, not
# volume; the manuscript states this and verificar_cifras.py checks the residual.
print('estado 1955: area %.1f km2 (espesor se resuelve en delta_h_serie.py)'
      % (len(GID) * PA))

# ------------------------------------------------------- validation against Malmros
alfa = gl.index[gl.NOM_GLA == 'OLIVARES ALFA']
if len(alfa):
    i = int(alfa[0])
    a_hoy = sum((gid == j).sum() for j in COMPLEJO) * PA
    a_55 = sum((GID == j).sum() for j in COMPLEJO) * PA
    print('\nVALIDACION complejo Olivares Alfa:')
    print('  reconstruido 1955 %.1f km2 -> hoy %.1f km2  (%.0f %%)'
          % (a_55, a_hoy, 100 * (a_hoy - a_55) / a_55))
    print('  Malmros et al. (2016): %.1f km2 en 1955 -> -63 %% a 2013' % ALFA_1955_OBS)
    print('  error en el area de 1955: %+.0f %%' % (100 * (a_55 - ALFA_1955_OBS) / ALFA_1955_OBS))

np.savez_compressed('estado_1955.npz', gid=GID, banda=BANDA, z=Z, hr=HR, dhn=DHN,
                    h_hoy=H_HOY, px_area_km2=PA, anillo=(H_HOY <= 0))
print('\nestado_1955.npz guardado')
