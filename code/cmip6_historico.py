"""Corrige el sesgo del experimento HISTORICO de CMIP6 (1981-2014) con el mismo QDM.

POR QUE HACE FALTA
  `cmip6_corregir.py` solo guardo los escenarios. Sin el historico corregido no hay una
  linea base por modelo, y las proyecciones solo se pueden mostrar en valor absoluto. Eso
  produjo un salto de +70 % entre la reconstruccion (que termina en la megasequia, con
  7,5 m3/s en 2020-2025) y el inicio de las proyecciones (~13 m3/s), porque la referencia
  del QDM es 1981-2014, mucho mas humeda que la ultima decada observada. El salto no es un
  error del modelo: es un cambio de periodo de referencia. Pero en una figura engana.

  Con el historico corregido, cada modelo se corre tambien sobre 1981-2014 y las
  proyecciones se expresan como CAMBIO RELATIVO a su propia linea base, que es la practica
  estandar y elimina el salto.

  Se usa exactamente el mismo QDM que para los escenarios: el historico se trata como el
  periodo "futuro" contra la referencia observada, de modo que el metodo es identico y la
  comparacion entre historico corregido y escenarios corregidos es consistente.
"""
import numpy as np, pandas as pd

import os as _os
_here = _os.path.dirname(_os.path.abspath(__file__)) if "__file__" in globals() else _os.getcwd()
_os.chdir(_here)                      # run from anywhere: paths below are relative to this file
def _p(f):                            # a file of the repository's results/ folder, if not here
    return f if _os.path.exists(f) else _os.path.join("..", "results", f)
obs = pd.read_csv("meteo_empalme_1981_2026.csv", parse_dates=["Date"]).set_index("Date")
ref = obs.loc["1981-01-01":"2014-12-31"]
mod = pd.read_csv("cmip6_series.csv", parse_dates=["date"])
QS = np.linspace(0.001, 0.999, 300)
inv = lambda q, tau: np.interp(tau, QS, q)
tau_de = lambda x, q: np.interp(x, q, QS, left=QS[0], right=QS[-1])

salida = []
for modelo, g in mod.groupby("modelo"):
    h = g[(g.escenario == "historical") & (g.date >= "1981-01-01") & (g.date <= "2014-12-31")].copy()
    if not len(h):
        continue
    tas_c = np.empty(len(h)); pr_c = np.empty(len(h))
    for mes in range(1, 13):
        k = h.date.dt.month.values == mes
        if not k.any():
            continue
        qo_t = np.quantile(ref["T"][ref.index.month == mes], QS)
        qh_t = np.quantile(h.tas.values[k], QS)
        tau = tau_de(h.tas.values[k], qh_t)
        tas_c[k] = inv(qo_t, tau) + (h.tas.values[k] - inv(qh_t, tau))
        qo_p = np.quantile(ref["P"][ref.index.month == mes], QS)
        qh_p = np.quantile(h.pr.values[k], QS)
        taup = tau_de(h.pr.values[k], qh_p)
        razon = h.pr.values[k] / np.maximum(inv(qh_p, taup), 0.01)
        pr_c[k] = inv(qo_p, taup) * np.clip(razon, 0.1, 10)
    h["T"] = tas_c; h["P"] = np.maximum(pr_c, 0)
    salida.append(h[["modelo", "escenario", "date", "T", "P"]])

out = pd.concat(salida)
B = np.array([0.5466, 0.0636, -0.1766, -0.6246, 0.0414, 0.0088])
doy = out.date.dt.dayofyear.values
X = np.column_stack([np.ones(len(out)), out["T"].values,
                     np.sin(2*np.pi*doy/365), np.cos(2*np.pi*doy/365),
                     np.sin(4*np.pi*doy/365), np.cos(4*np.pi*doy/365)])
out["PET"] = np.clip(X @ B, 0, None)
out.to_csv("cmip6_historico_corregido.csv", index=False)
print("cmip6_historico_corregido.csv: %d models, %d rows" % (out.modelo.nunique(), len(out)))

print("\ncheck 1981-2014 (corrected against observed):")
print("  observed: T %+.2f C | P %4.0f mm/a" % (ref["T"].mean(), ref["P"].mean()*365.25))
r = out.groupby("modelo").agg(T=("T", "mean"), P=("P", "mean"))
r["P"] *= 365.25
r["dT"] = r["T"] - ref["T"].mean()
r["dP_%"] = 100*(r["P"]/(ref["P"].mean()*365.25) - 1)
print(r.round(2).to_string())
print("\nmedian residual bias: dT %+.2f C | dP %+.1f %%" % (r.dT.median(), r["dP_%"].median()))
