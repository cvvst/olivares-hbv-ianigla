"""Area de hielo por banda, 1955-2026: integracion dinamica Delta-h.

POR QUE SE REESCRIBIO
  La version anterior PRESCRIBIA el area entre los dos inventarios y derivaba el espesor
  aparte. Eso dejaba dos partes del modulo inconsistentes entre si:

      reconstruccion 1955->2019 (area prescrita):   13,5 km2 de area por km3 perdido
      tabla Delta-h dinamica:                        7,1 km2 por km3

  es decir, los inventarios exigen 1,9 veces mas perdida de area por unidad de volumen
  que la que Delta-h entrega. Y la validacion con los contornos anuales de Claudio Bravo
  decia lo mismo de forma independiente: el modulo predecia el 47 % de la tasa de
  retroceso observada en Olivares Alfa, o sea 2,1 veces lento. Dos lineas independientes
  dan el mismo factor ~2.

LA PIEZA QUE FALTABA: ESPESOR MINIMO VIABLE
  Delta-h adelgaza hasta cero antes de quitar area. En la realidad el hielo marginal
  delgado deja de fluir, se desintegra en parches estancados y deja de ser glaciar mucho
  antes de llegar a espesor nulo. Se introduce h_min: un pixel deja de ser glaciar cuando
  su espesor baja de h_min. Es un solo parametro, con significado fisico, determinado por
  una observacion (el area del inventario en su propia fecha) y validado contra otra
  independiente (los contornos anuales de Alfa, que no entran en el ajuste).

ESTRUCTURA, SIN AREA PRESCRITA
  - Estado de 1955: area 111 km2 (Ayala et al. 2020) con el anillo reconstruido; el
    espesor se escribe h_1955 = h_hoy + Fs*dh_norm, con Fs fijado por consistencia de
    volumen con el balance de masa acumulado del modelo.
  - Se integra hacia adelante con el balance de masa del modelo, Delta-h dinamico y h_min.
  - h_min se resuelve pidiendo que el area del anio del inventario sea la del inventario.
  - El area de cada anio es RESULTADO, no dato.

FECHA DEL INVENTARIO
  El inventario DGA no es de 2023: FECHA_ACTU es la fecha de actualizacion de la base.
  INVE_FECHA da 2019 en el 51,7 % del area y 2020 en el 48,0 % (media ponderada 2019,5).
  Se ancla en el anio hidrologico 2019.
"""
import os, glob
import numpy as np, pandas as pd, geopandas as gpd

import os as _os
_here = _os.path.dirname(_os.path.abspath(__file__)) if "__file__" in globals() else _os.getcwd()
_os.chdir(_here)                      # run from anywhere: paths below are relative to this file
def _p(f):                            # a file of the repository's results/ folder, if not here
    return f if _os.path.exists(f) else _os.path.join("..", "results", f)
RHO = 0.9
A_1955, A_INV, ANIO_INV = 111.0, 74.5, 2019
MB_FILE = os.environ.get('MB_FILE', _p('mb_anual_v13b.csv'))

d = np.load('estado_1955.npz')
gid, banda, z0 = d['gid'], d['banda'], d['z'].astype(float)
h_hoy, dhn0, anillo = d['h_hoy'].astype(float), d['dhn'].astype(float), d['anillo']
PA = float(d['px_area_km2']); PX = PA * 1e6
gl = pd.read_csv('glaciares_clase.csv').set_index('gid')
COEF = {'grande': (-0.02, 0.12, 0.00, 6), 'media': (-0.05, 0.19, 0.01, 4),
        'chica': (-0.30, 0.60, 0.09, 2)}
ug, gi = np.unique(gid, return_inverse=True); ng = len(ug)
cl = gl.clase.reindex(ug).values
A_, B_, C_, G_ = (np.array([COEF[c][k] for c in cl]) for k in range(4))

mb = pd.read_csv(MB_FILE).set_index('hy')
MB_PRE = mb.mb_med.loc[1982:1991].mean()
anios = np.arange(1955, 2027)
mbs = np.array([mb.mb_med.get(t, MB_PRE) if t >= 1982 else MB_PRE for t in anios])
print('balance de masa desde %s | 1982-1991 = %.0f mm w.e./a (se usa para 1955-1981)'
      % (MB_FILE, MB_PRE))

_g = gpd.read_file('geod/gl_hielo.shp').to_crs(32719).reset_index(drop=True)
_g['gid'] = np.arange(1, len(_g) + 1)
_a = _g[_g.NOM_GLA == 'OLIVARES ALFA'].iloc[0]
_dist = _g.geometry.distance(_a.geometry) / 1000
es_alfa = gid == int(_a.gid)
es_comp = np.isin(gid, list(_g.gid[(_dist < 1.1) & (_g.NOM_GLA.isin(['OLIVARES ALFA', 'S/N']))]))

h_anillo = np.zeros(len(z0))
for j in range(ng):
    m = gi == j
    hoy, ani = m & ~anillo, m & anillo
    if not ani.any() or not hoy.any():
        continue
    z_hoy_min, z_55_min = z0[hoy].min(), z0[ani].min()
    frente = h_hoy[hoy][z0[hoy] <= np.quantile(z0[hoy], 0.10)]
    h_f = float(np.mean(frente)) if len(frente) else float(h_hoy[hoy].mean())
    h_f = min(h_f, 2.0 * np.median(h_hoy[h_hoy > 0]))
    h_anillo[ani] = h_f * np.clip((z0[ani] - z_55_min) / max(z_hoy_min - z_55_min, 1.0), 0.05, 1.0)

V_INV = (h_hoy * PX).sum() / 1e9


def curva(vivo):
    zmax = np.full(ng, -1e9); zmin = np.full(ng, 1e9)
    np.maximum.at(zmax, gi[vivo], z0[vivo]); np.minimum.at(zmin, gi[vivo], z0[vivo])
    rg = np.maximum(zmax - zmin, 1.0)
    hr = np.zeros(len(z0))
    hr[vivo] = (zmax[gi[vivo]] - z0[vivo]) / rg[gi[vivo]]
    o = np.clip((hr + A_[gi]) ** G_[gi] + B_[gi] * (hr + A_[gi]) + C_[gi], 0, None)
    o[~vivo] = 0.0
    return o


def paso(h, dV, hmin):
    """Quita dV m3 de hielo con Delta-h. Un pixel deja de ser glaciar cuando su espesor
    baja de hmin; su volumen remanente se redistribuye entre los que siguen vivos."""
    vivo = h > hmin
    if not vivo.any() or dV <= 0:
        return h
    dhn = curva(vivo)
    a_g = np.bincount(gi[vivo], minlength=ng) * PX
    dV_g = dV * a_g / a_g.sum()
    h = h.copy()
    for _ in range(20):
        den = np.bincount(gi, weights=dhn * PX, minlength=ng)
        fs = np.where(den > 0, dV_g / np.maximum(den, 1e-9), 0.0)
        hn = h - fs[gi] * dhn
        corte = (h > hmin) & (hn <= hmin)
        if not corte.any():
            return np.where(h > hmin, np.maximum(hn, 0.0), h)
        sobra = np.bincount(gi[corte], weights=(h[corte] - hmin) * PX, minlength=ng)
        h = np.where((h > hmin) & ~corte, hn, np.where(corte, 0.0, h))
        dhn[corte] = 0.0
        dV_g = sobra
        if not (h > hmin).any():
            return h
    return h


H_FIN = {}

def integrar(Fs, hmin, guardar=False):
    h = np.where(anillo, h_anillo, h_hoy + Fs * dhn0)
    filas, porbanda = [], []
    for t, mbt in zip(anios, mbs):
        if guardar and t == 2026:
            H_FIN['h'] = h.copy()
        vivo = h > hmin
        a = vivo.sum() * PA
        filas.append((int(t), a, (h[vivo] * PX).sum() / 1e9,
                      (vivo & es_alfa).sum() * PA, (vivo & es_comp).sum() * PA))
        if guardar:
            porbanda.append((int(t), np.bincount(banda[vivo], minlength=50)))
        h = paso(h, -mbt / 1000.0 * (a * 1e6) / RHO, hmin)
    hist = pd.DataFrame(filas, columns=['anio', 'area_km2', 'vol_km3', 'alfa_km2', 'complejo_km2'])
    return (hist, porbanda) if guardar else hist


Fs, hmin = 20.0, 6.0
for _ in range(3):
    h0 = integrar(Fs, hmin)
    k = anios <= ANIO_INV
    dV = (-mbs[k] / 1000.0 * (h0.area_km2.values[k] * 1e6) / RHO).sum() / 1e9
    base = (np.where(anillo, h_anillo, h_hoy) * PX).sum() / 1e9
    Fs = max((V_INV + dV - base) * 1e9 / (dhn0[~anillo] * PX).sum(), 0.0)

lo, hi = 0.0, 40.0
for _ in range(32):
    mid = (lo + hi) / 2
    if float(integrar(Fs, mid).set_index('anio').loc[ANIO_INV, 'area_km2']) > A_INV:
        lo = mid
    else:
        hi = mid
hmin = (lo + hi) / 2
hist, porbanda = integrar(Fs, hmin, guardar=True)
H = hist.set_index('anio')

print('\nFs = %.1f m | h_min = %.2f m (espesor minimo viable)' % (Fs, hmin))
print('volumen 1955 %.3f km3 (espesor medio %.1f m)' % (H.loc[1955, 'vol_km3'],
      1000 * H.loc[1955, 'vol_km3'] / H.loc[1955, 'area_km2']))
print('area %d = %.1f km2 (inventario %.1f)' % (ANIO_INV, H.loc[ANIO_INV, 'area_km2'], A_INV))

print('\n        area(km2)  vol(km3)  espesor(m)')
for t in [1955, 1970, 1990, 2000, 2010, 2019, 2026]:
    r = H.loc[t]
    print('  %d   %6.1f    %6.3f     %5.1f' % (t, r.area_km2, r.vol_km3,
          1000 * r.vol_km3 / max(r.area_km2, .01)))

print('\n  perdida de area por decada (km2):')
for d0 in range(1960, 2030, 10):
    a, b = max(d0 - 10, 1955), min(d0, 2026)
    print('    %d-%d  %+.1f' % (a, b, H.loc[b, 'area_km2'] - H.loc[a, 'area_km2']))

bas = pd.read_csv('basin_05706001_sin_rocosos.csv')
tot = dict(zip(bas.elev_band.astype(int), bas.total_area_km2.astype(float)))
out = []
for t, cnt in porbanda:
    for b_ in sorted(tot):
        ai = min(float(cnt[b_]) * PA if b_ < len(cnt) else 0.0, tot[b_])
        out.append({'anio': t, 'elev_band': b_, 'total_area_km2': tot[b_],
                    'ice_area_km2': ai, 'soil_area_km2': tot[b_] - ai})
pd.DataFrame(out).to_csv('area_bandas_1955_2026.csv', index=False)
hist.to_csv('area_glaciar_1955_2026.csv', index=False)
np.save('hmin_dh.npy', np.array([hmin]))
# Pixel-level state in 2026: the starting point of the projections, so that the Delta-h
# table begins exactly where the historical reconstruction ends and not at the raw 2019
# inventory (which, with h_min, no longer describes the 2026 geometry).
np.savez_compressed('estado_2026.npz', h=H_FIN['h'], gid=gid, banda=banda, z=z0,
                    px_area_km2=PA, hmin=hmin)
print('estado_2026.npz guardado: area %.1f km2, volumen %.3f km3'
      % ((H_FIN['h'] > hmin).sum() * PA, (H_FIN['h'] * PX).sum() / 1e9))

obs = []
for y in range(2016, 2022):
    f = glob.glob('contornos_claudio/%d/%d/OA%d.shp' % (y, y, y))
    if f:
        obs.append((y, gpd.read_file(f[0]).to_crs(32719).geometry.area.sum() / 1e6))
if obs:
    o = pd.DataFrame(obs, columns=['anio', 'obs_km2']).merge(
        hist[['anio', 'alfa_km2', 'complejo_km2']], on='anio')
    o['dif_%'] = 100 * (o.alfa_km2 / o.obs_km2 - 1)
    print('\nVALIDACION con los contornos anuales de Claudio Bravo (Olivares Alfa).')
    print('No entran en el ajuste de Fs ni de h_min: son prediccion.')
    print(o.round(2).to_string(index=False))
    n = len(o) - 1
    r_obs = 100 * ((o.obs_km2.iloc[-1] / o.obs_km2.iloc[0]) ** (1 / n) - 1)
    r_mod = 100 * ((o.alfa_km2.iloc[-1] / o.alfa_km2.iloc[0]) ** (1 / n) - 1)
    print('  tasa 2016-2021: observada %+.2f %%/a | modelada %+.2f %%/a | el modelo da el %.0f %%'
          % (r_obs, r_mod, 100 * r_mod / r_obs))
    o.to_csv('validacion_contornos_alfa.csv', index=False)

s = (H.loc[1955, 'area_km2'] - H.loc[ANIO_INV, 'area_km2']) / \
    (H.loc[1955, 'vol_km3'] - H.loc[ANIO_INV, 'vol_km3'])
print('\nsensibilidad area/volumen: %.1f km2 por km3' % s)
print('area_bandas_1955_2026.csv y area_glaciar_1955_2026.csv guardados')
