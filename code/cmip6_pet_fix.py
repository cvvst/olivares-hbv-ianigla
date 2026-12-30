import os as _os
_here = _os.path.dirname(_os.path.abspath(__file__)) if "__file__" in globals() else _os.getcwd()
_os.chdir(_here)                      # run from anywhere: paths below are relative to this file
def _p(f):                            # a file of the repository's results/ folder, if not here
    return f if _os.path.exists(f) else _os.path.join("..", "results", f)
# Refits the PET of the CMIP6 series against the PET series the hydrological model
# uses. The coefficients hard-coded in the other CMIP6 scripts biased it by -51 %.
import numpy as np, pandas as pd

obs = pd.read_csv("meteo_empalme_1981_2026.csv", parse_dates=["Date"]).set_index("Date")


def diseno(fechas, T):
    d = fechas.dayofyear.values
    return np.column_stack([np.ones(len(d)), np.asarray(T),
                            np.sin(2*np.pi*d/365), np.cos(2*np.pi*d/365),
                            np.sin(4*np.pi*d/365), np.cos(4*np.pi*d/365)])


fit = obs.loc["1981-01-01":"2014-12-31"]
B, *_ = np.linalg.lstsq(diseno(fit.index, fit["T"].values), fit.PET.values, rcond=None)
print("refitted coefficients:", np.round(B, 4))

val = obs.loc["2015-01-01":"2019-12-31"]
pv = np.clip(diseno(val.index, val["T"].values) @ B, 0, None)
print("validation 2015-2019: bias %+.1f %% | r %.3f | RMSE %.3f mm/d"
      % (100*(pv.mean()/val.PET.mean()-1), np.corrcoef(pv, val.PET)[0, 1],
         np.sqrt(((pv - val.PET.values)**2).mean())))

for f in ["cmip6_corregido.csv", "cmip6_historico_corregido.csv"]:
    d = pd.read_csv(f, parse_dates=["date"])
    antes = d.PET.mean()
    d["PET"] = np.clip(diseno(pd.DatetimeIndex(d.date), d["T"].values) @ B, 0, None)
    d.to_csv(f, index=False)
    print("%-32s PET %.3f -> %.3f mm/d (%.0f -> %.0f mm/a)"
          % (f, antes, d.PET.mean(), antes*365.25, d.PET.mean()*365.25))

h = pd.read_csv("cmip6_historico_corregido.csv", parse_dates=["date"])
h = h[(h.date >= "1981-01-01") & (h.date <= "2014-12-31")]
g = h.groupby("modelo").agg(P=("P", "mean"), PET=("PET", "mean"))
k = fit
print("\nP - PET, 1981-2014 (available water):")
print("  observed      %4.0f mm/a" % ((k.P.mean() - k.PET.mean())*365.25))
print("  CMIP6 median  %4.0f mm/a" % ((g.P.median() - g.PET.median())*365.25))
