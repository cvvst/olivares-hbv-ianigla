"""Tabla de retroceso Delta-h: area de hielo por banda en funcion del volumen perdido.

IDEA
  La parametrizacion Delta-h define, para una geometria dada, un ORDEN de desaparicion
  de los pixeles. Por eso el estado del glaciar es una familia de un solo parametro: el
  volumen perdido acumulado. Basta precalcular la tabla una vez y, en la proyeccion, el
  acoplamiento anio a anio se reduce a interpolar en ella. Es exacto, no aproximado, y
  evita tener que resolver Delta-h dentro del modelo hidrologico.

  Se parte del estado observado actual (area del inventario DGA, espesor hibrido
  Millan/DGA), que es el caso para el que Delta-h fue construida: solo retroceso.

Salida: tabla_dh.csv  (vol_perdido_km3, area_total_km2, y una columna por banda)
"""
import numpy as np, pandas as pd

import os as _os
_here = _os.path.dirname(_os.path.abspath(__file__)) if "__file__" in globals() else _os.getcwd()
_os.chdir(_here)                      # run from anywhere: paths below are relative to this file
def _p(f):                            # a file of the repository's results/ folder, if not here
    return f if _os.path.exists(f) else _os.path.join("..", "results", f)
RHO = 0.9
PASO = 0.02      # km3 of ice per step
# Minimum viable ice thickness, solved in delta_h_serie.py against the inventory area.
# It must be the SAME here, or the projections would use a different area-volume response
# from the historical run: Delta-h without h_min removes 7.1 km2 per km3 and the
# inventories require 13.5, so the projections would halve the area loss.
HMIN = float(np.load('hmin_dh.npy')[0]) if __import__('os').path.exists('hmin_dh.npy') else 0.0

# Starts from the 2026 state left by the historical reconstruction, not from the raw
# inventory: with h_min the 2019 inventory no longer describes the 2026 geometry.
import os as _os
_f = 'estado_2026.npz' if _os.path.exists('estado_2026.npz') else 'px_hielo.npz'
d = np.load(_f)
print('geometria inicial desde', _f)
gid, banda, z0, h = d['gid'], d['banda'], d['z'].astype(float), d['h'].astype(float)
PA = float(d['px_area_km2'])
gl = pd.read_csv('glaciares_clase.csv').set_index('gid')
COEF = {'grande': (-0.02, 0.12, 0.00, 6), 'media': (-0.05, 0.19, 0.01, 4),
        'chica': (-0.30, 0.60, 0.09, 2)}
ug, gi = np.unique(gid, return_inverse=True)
ng = len(ug)
cl = gl.clase.reindex(ug).values
A_, B_, C_, G_ = (np.array([COEF[c][k] for c in cl]) for k in range(4))
PX = PA * 1e6

bas = pd.read_csv('basin_05706001_sin_rocosos.csv')
tot = dict(zip(bas.elev_band.astype(int), bas.total_area_km2.astype(float)))
bandas_ord = sorted(tot)

V0 = (h * PX).sum() / 1e9
print('estado inicial: area %.1f km2 | volumen %.3f km3 | h_min = %.2f m'
      % ((h > HMIN).sum() * PA, V0, HMIN))


def curva(vivo):
    zmax = np.full(ng, -1e9); zmin = np.full(ng, 1e9)
    np.maximum.at(zmax, gi[vivo], z0[vivo])
    np.minimum.at(zmin, gi[vivo], z0[vivo])
    rg = np.maximum(zmax - zmin, 1.0)
    hr = np.zeros(len(z0))
    hr[vivo] = (zmax[gi[vivo]] - z0[vivo]) / rg[gi[vivo]]
    out = np.clip((hr + A_[gi]) ** G_[gi] + B_[gi] * (hr + A_[gi]) + C_[gi], 0, None)
    out[~vivo] = 0.0
    return out


def paso(h, dV_m3):
    """Quita dV_m3 de hielo repartiendolo con Delta-h; resuelve el recorte iterando."""
    vivo = h > HMIN
    if not vivo.any() or dV_m3 <= 0:
        return h
    dhn = curva(vivo)
    a_g = np.bincount(gi[vivo], minlength=ng) * PX
    dV_g = dV_m3 * a_g / a_g.sum()
    h = h.copy()
    for _ in range(20):
        den = np.bincount(gi, weights=dhn * PX, minlength=ng)
        fs = np.where(den > 0, dV_g / np.maximum(den, 1e-9), 0.0)
        h_new = h - fs[gi] * dhn
        corte = (h > HMIN) & (h_new <= HMIN)
        if not corte.any():
            return np.where(h > HMIN, np.maximum(h_new, 0.0), h)
        sobra = np.bincount(gi[corte], weights=(h[corte] - HMIN) * PX, minlength=ng)
        h = np.where((h > HMIN) & ~corte, h_new, np.where(corte, 0.0, h))
        dhn[corte] = 0.0
        dV_g = sobra
        if not (h > HMIN).any():
            return h
    return h


filas = []
v_perd = 0.0
while True:
    vivo = h > HMIN
    cnt = np.bincount(banda[vivo], minlength=50)
    fila = {'vol_perdido_km3': v_perd, 'area_total_km2': vivo.sum() * PA,
            'vol_km3': (h * PX).sum() / 1e9}
    for b_ in bandas_ord:
        fila['b%d' % b_] = min(float(cnt[b_]) * PA if b_ < len(cnt) else 0.0, tot[b_])
    filas.append(fila)
    if not vivo.any() or v_perd > V0:
        break
    h = paso(h, PASO * 1e9)
    v_perd += PASO

t = pd.DataFrame(filas)
t.to_csv('tabla_dh.csv', index=False)
print('tabla_dh.csv: %d escalones de %.2f km3' % (len(t), PASO))
print('\n vol perdido   area    espesor')
for v in [0, 0.5, 1.0, 2.0, 3.0, 4.0]:
    r = t.iloc[(t.vol_perdido_km3 - v).abs().idxmin()]
    print('  %5.2f km3  %5.1f km2  %5.1f m'
          % (r.vol_perdido_km3, r.area_total_km2,
             1000 * r.vol_km3 / max(r.area_total_km2, .01)))
print('\nmitad del area (%.1f km2) se alcanza perdiendo %.2f km3 (%.0f %% del volumen)'
      % (len(gid) * PA / 2,
         float(t.vol_perdido_km3[t.area_total_km2 <= len(gid) * PA / 2].iloc[0]),
         100 * float(t.vol_perdido_km3[t.area_total_km2 <= len(gid) * PA / 2].iloc[0]) / V0))
