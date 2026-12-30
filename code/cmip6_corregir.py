"""Corrige el sesgo de las series CMIP6 con Quantile Delta Mapping (Cannon et al., 2015, J. Climate).
QDM corrige la distribucion completa contra el forzante historico y, a diferencia del mapeo de
cuantiles simple, CONSERVA el cambio relativo que el modelo proyecta en cada cuantil: por eso es
el metodo recomendado cuando interesan los extremos, como aqui, donde el derretimiento depende de
los dias calidos y no solo del promedio.
Referencia del periodo historico: 1981-2014 del forzante que usa el modelo hidrologico.
Temperatura: aditivo. Precipitacion: multiplicativo.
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

def inv(q_vals, tau):           # cuantil empirico interpolado
    return np.interp(tau, QS, q_vals)

def tau_de(x, q_vals):          # non-exceedance probability
    return np.interp(x, q_vals, QS, left=QS[0], right=QS[-1])

salida = []
for modelo, g in mod.groupby("modelo"):
    h = g[g.escenario == "historical"]
    h = h[(h.date >= "1981-01-01") & (h.date <= "2014-12-31")]
    for exp in ["ssp1_2_6", "ssp2_4_5", "ssp5_8_5"]:
        f = g[g.escenario == exp].copy()
        tas_c = np.empty(len(f)); pr_c = np.empty(len(f))
        for mes in range(1, 13):
            kf = f.date.dt.month.values == mes
            if not kf.any():
                continue
            qo_t = np.quantile(ref["T"][ref.index.month == mes], QS)
            qh_t = np.quantile(h.tas[h.date.dt.month == mes], QS)
            qf_t = np.quantile(f.tas.values[kf], QS)
            tau = tau_de(f.tas.values[kf], qf_t)
            tas_c[kf] = inv(qo_t, tau) + (f.tas.values[kf] - inv(qh_t, tau))   # aditivo
            qo_p = np.quantile(ref["P"][ref.index.month == mes], QS)
            qh_p = np.quantile(h.pr[h.date.dt.month == mes], QS)
            qf_p = np.quantile(f.pr.values[kf], QS)
            taup = tau_de(f.pr.values[kf], qf_p)
            razon = f.pr.values[kf] / np.maximum(inv(qh_p, taup), 0.01)        # multiplicativo
            pr_c[kf] = inv(qo_p, taup) * np.clip(razon, 0.1, 10)
        f["T"] = tas_c; f["P"] = np.maximum(pr_c, 0)
        salida.append(f[["modelo", "escenario", "date", "T", "P"]])

out = pd.concat(salida)
# PET from the same regression fitted to CR2MET (T plus day-of-year harmonics)
B = np.array([0.5466, 0.0636, -0.1766, -0.6246, 0.0414, 0.0088])
doy = out.date.dt.dayofyear.values
X = np.column_stack([np.ones(len(out)), out["T"].values,
                     np.sin(2*np.pi*doy/365), np.cos(2*np.pi*doy/365),
                     np.sin(4*np.pi*doy/365), np.cos(4*np.pi*doy/365)])
out["PET"] = np.clip(X @ B, 0, None)
out.to_csv("cmip6_corregido.csv", index=False)

print("--- check: corrected historical period against observed forcing (1981-2014) ---")
for modelo, g in mod.groupby("modelo"):
    h = g[(g.escenario == "historical") & (g.date >= "1981-01-01") & (g.date <= "2014-12-31")]
    print("%-16s raw: T %+.1f C, P %4.0f mm/a | observed: T %+.1f C, P %4.0f mm/a"
          % (modelo, h.tas.mean(), h.pr.mean()*365.25, ref["T"].mean(), ref["P"].mean()*365.25))
print("\n--- projected changes (2080-2099 against 1995-2014), median of the 12 models ---")
base = mod[(mod.escenario == "historical") & (mod.date >= "1995-01-01") & (mod.date <= "2014-12-31")]
bq = base.groupby("modelo").agg(T0=("tas", "mean"), P0=("pr", "mean"))
for exp in ["ssp1_2_6", "ssp2_4_5", "ssp5_8_5"]:
    f = mod[(mod.escenario == exp) & (mod.date >= "2080-01-01") & (mod.date <= "2099-12-31")]
    fq = f.groupby("modelo").agg(T1=("tas", "mean"), P1=("pr", "mean")).join(bq)
    print("%-10s  dT %+.1f C [%+.1f a %+.1f] | dP %+.0f %% [%+.0f a %+.0f]" % (exp,
      (fq.T1-fq.T0).median(), (fq.T1-fq.T0).min(), (fq.T1-fq.T0).max(),
      100*(fq.P1/fq.P0-1).median(), 100*(fq.P1/fq.P0-1).min(), 100*(fq.P1/fq.P0-1).max()))
