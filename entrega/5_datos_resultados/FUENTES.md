# Data provenance

What each file in `5_datos_resultados/` is and where it comes from. Anything marked
**external** was not produced by this work and can be checked against its source; the
rest are model outputs.

## External data

| File | Provenance |
|---|---|
| `natur_altomaipo.csv` | **External.** Naturalized mean annual streamflow of the Olivares River above its junction with the Colorado, Table A1.4 of the Maipo basin water balance prepared by CONIC-BF Ingenieros Civiles Consultores (February 2008, Final Report Rev. C) as Annex 13 of the hydrological studies of Addendum 1 of the Alto Maipo environmental impact assessment. The table covers 1950/51–2004/05 for a stated area of 538 km², with a long-term mean of 9.15 m³/s; the years 1980/81 to 2004/05 are used here. Section 3.3.2 of that report states that the Olivares and Colorado records were naturalized by adding back the flows captured by the Alfalfal plant. Public document at https://www3.dfc.gov/environment/eia/aesgener/pwrplnt/addendum1/Annex%2013%20-%20Hydrology%20Studies.pdf |
| `basin_05706001_sin_rocosos.csv` | Discretization into 100 m bands, built on a 29 m grid from the DEM and the public glacier inventory (DGA, 2022). Rock glaciers are excluded from the ice fraction and treated as soil. |
| `conjunto_comportamiento_v13b.csv` | The 633 parameter sets that meet the three behavioural criteria, out of 24,000 sampled. |

Source layers outside this folder: the public glacier inventory (DGA, 2022) clipped to the
basin (`_datos_entrada/Area_Estudio/glaciares_cuenca.shp`, 123 bodies: 66 bare ice and 57
rock glaciers), the basin polygon (`_datos_entrada/Area_Estudio/cuenca_reproyect.shp`,
541.56 km²), the ice thickness of Millan et al. (2022) (`espesor/espesor_olivares.tif`),
the geodetic mass balance of Hugonnet et al. (2021), MODIS MOD10A1.061 snow cover, the
CR2MET and ERA5-Land forcing, and twelve CMIP6 models.

## Model outputs

| File | What it holds |
|---|---|
| `anual_obs_vs_natural_dh_v13b.csv` | Observed and simulated natural annual streamflow (median and 5–95 percentiles), precipitation, and a flag for years with at least 90 % of days observed. |
| `aporte_hielo_dh_v13b.csv` | Annual fraction of streamflow contributed by ice melt, with its range, and the ice area of the year. |
| `componentes_dh_v13b_por_set.rds` | Ice melt and total streamflow by year **and by parameter set** (632 series). This is the file that allows checking whether a trend keeps its sign within each ensemble member, and not only in the median. |
| `area_bandas_1955_2026.csv`, `area_glaciar_1955_2026.csv` | Ice and soil area by band and by year, output of the Δh module. |
| `espesor_bandas.csv` | Mean ice thickness by band. |
| `mb_anual_v13b.csv` | Simulated annual glacier mass balance. |
| `metricas_v13b.csv`, `sca_metricas_v13b.txt` | Performance metrics for streamflow and snow cover. |
| `base_hist_v13b.csv`, `proyeccion_v13b.csv` | Historical reference and 2026–2099 projections by model and scenario. |

## Why 632 and not 633

The behavioural ensemble has 633 parameter sets. One of them, with the glacier storage
factor at the top of its range, overflows numerically when integrating the variable-area
reconstruction, and the routine excludes it and reports this. The reconstructed series
and everything derived from them are therefore computed over 632 sets. The number is printed in the output of `reconstruccion_dh_v13b.R`.
