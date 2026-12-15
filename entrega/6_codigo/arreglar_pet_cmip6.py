"""Corrige la PET de las series CMIP6.

EL ERROR
  `cmip6_corregir.py` y `cmip6_historico.py` calculaban la PET con coeficientes de
  regresion fijos en el codigo:
      B = [0.5466, 0.0636, -0.1766, -0.6246, 0.0414, 0.0088]
  Esos coeficientes NO corresponden a la serie de PET que usa el modelo hidrologico
  (`meteo_empalme_1981_2026.csv`). Aplicados a los mismos dias de 1981-2014 dan
  260 mm/a contra 536 mm/a observados: un sesgo de -51 %. Ademas el coeficiente del
  coseno anual tiene el signo cambiado (-0,62 contra +0,41), de modo que la PET tambien
  quedaba desfasada de estacion.

  Consecuencia: en las proyecciones el agua disponible P - PET subia de 660 a 916 mm/a
  (+39 %), lo que inflaba el caudal proyectado. El salto entre la reconstruccion y el
  inicio de la proyeccion NO era solo un cambio de periodo de referencia: era este error.

  La reconstruccion historica NO esta afectada: usa la PET de meteo_empalme directamente,
  no la regresion. Solo hay que rehacer las proyecciones.

LA CORRECCION
  Se reajusta la regresion (PET ~ T + armonicos del dia del anio) contra la serie que el
  modelo usa de verdad, 1981-2014, y se valida fuera de muestra en 2015-2019:
      ajuste:     sesgo  0,0 %, r 0,933
      validacion: sesgo -0,4 %, r 0,932, RMSE 0,291 mm/d
  T y P no se tocan: su correccion por QDM es independiente y esta verificada.
"""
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
