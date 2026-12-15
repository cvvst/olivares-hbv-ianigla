# Data and code: non-natural streamflow and glacier contribution in the Olivares River (central Andes of Chile)

Supporting material for the article by Macarena Pérez-Cuevas, Tomás Pérez-Cuevas and
Claudio Bravo, submitted to *Cold Regions Science and Technology*. It contains the
application of the HBV.IANIGLA glacio-hydrological model to the Olivares River basin
(DGA gauge 05706001, 541.6 km²), the input data, the model results and the scripts that
recompute the figures reported in the article.

## Contents

| Folder | What it holds |
|---|---|
| `entrega/6_codigo/` | Monte Carlo / GLUE calibration (`calib_v13b.R` and the chain it loads: `setup.R`, `calib_natural.R`, `multiobj.R`, `sca_eval.R`, `calib_v3.R` to `calib_v13.R`; the `snow_seasonal` and `snow_sublim` routines in C++ and in R), the 1981–2025 reconstruction with variable glacier area, the Δh module, CMIP6 bias correction, projections, sensitivity tests and figures. Includes the prepared inputs: daily forcing (`meteo_*.csv`, `src/Entradas/`), MODIS snow cover by band (`modis/`), the ice layer (`geod/`) and the bias-corrected CMIP6 forcing (`cmip6_corregido.csv.gz`) |
| `entrega/5_datos_resultados/` | Model results: the behavioural ensemble (633 parameter sets), reconstructed annual series, ice contribution, melt and streamflow per parameter set (`componentes_dh_v13b_por_set.rds`), ice area and volume 1955–2026, mass balance and projections. `FUENTES.md` describes each file |
| `Ultima_VERSION/Olivares/Entradas/` | Daily CR2MET forcing 1981–2019, observed streamflow, the elevation-band discretization and its raster (`basin_05706001.tif`, 29 m grid) |
| `_datos_entrada/` | Daily streamflow at gauge 05706001, the basin polygon, layers of the public glacier inventory, basin and drainage network (`Area_Estudio/`), and CAMELS-CL streamflow and precipitation series for the Olivares (05706001) and the Colorado (05705001) |
| `CMIP6/` | Daily precipitation and temperature from twelve CMIP6 models (historical, SSP1-2.6, SSP2-4.5 and SSP5-8.5) around the basin |
| `contornos/` | Annual outlines of the Olivares Alfa glacier, 2016–2021 (one zip per year) |
| `espesor/` | Ice thickness of Millan et al. (2022) clipped to the basin |
| `cosipy_resumen/` | Mass balance and sublimation by elevation band simulated with COSIPY on Olivares Alfa |

Folder and file names are in Spanish because every script refers to them by relative
path; renaming them would break the chain.

## Dependencies

The versions the code was run with; other recent ones should work.

- **R 4.5** with `HBV.IANIGLA` (0.2.6), `Rcpp` (1.1), `dplyr` (1.2) and `readr` (2.2). The figures also use `ggplot2`, `tidyr` and `patchwork`. A C++ compiler (Rtools on Windows) is optional: without it, `calib_v13.R` uses the R translations of `snow_seasonal.cpp` and `snow_sublim.cpp`, which give identical results (also forced with `SNOW_R=1`). `parallel` spreads the calibration over `CORES` processes (outside Windows only).
- **Python 3.12** with `numpy` (1.26), `pandas` (2.2), `geopandas` (1.0), `shapely` (2.0), `rasterio` (1.3), `matplotlib` (3.10) and `scipy` (1.13). `cmip6_extraer.py` also needs `xarray` and `netCDF4`.

## Use

The scripts use relative paths and are run from `entrega/6_codigo/`.

### Full chain (from `entrega/6_codigo/`)

1. **Ice layer and Fig. 1.** `python regen_hielo.py` rebuilds `geod/gl_hielo.shp` from the inventory and the band raster. `IDIOMA=es python fig1_mapa.py` (or `IDIOMA=en`) writes `figuras/<language>/Fig1_area_estudio.png` and `.pdf`.
2. **Δh module.** In order: `python delta_h_prep.py` (`px_hielo.npz`, `glaciares_clase.csv`); `python delta_h.py` (`estado_1955.npz`); unzip each `../../contornos/<year>-*.zip` into `contornos_claudio/<year>/` and copy `../5_datos_resultados/mb_anual_v13b.csv` here; `python delta_h_serie.py` (`area_bandas_1955_2026.csv`, `area_glaciar_1955_2026.csv`, `estado_2026.npz`); `python delta_h_tabla.py` (`tabla_dh.csv`).
3. **Calibration.** `Rscript calib_v13b.R` samples 24,000 sets with a fixed seed (`NRUN`, `CORES` and `OUT` as environment variables) and writes `param_sets_v13b.csv`; those meeting the three criteria form `conjunto_comportamiento_v13b.csv`. `Rscript verificar_calibracion_v13b.R [n_sets|todos] [n_processes]` checks that the code reproduces the recorded metrics of that ensemble without repeating the full sampling.
4. **Reconstruction.** `Rscript reconstruccion_dh_v13b.R` runs the ensemble with the per-band areas from step 2 and writes `anual_obs_vs_natural_dh_v13b.csv`, `aporte_hielo_dh_v13b.csv`, `componentes_dh_v13b_por_set.rds` and `reconstruccion_dh_v13b.rds`. `Rscript componentes_v13b.R` writes `componentes_v13b.rds`.
5. **CMIP6 forcing.** `python cmip6_extraer.py` (reads `../../CMIP6/*.zip`), `python cmip6_corregir.py`, `python cmip6_historico.py` and `python arreglar_pet_cmip6.py`. To skip this step, just decompress `cmip6_corregido.csv.gz`.
6. **Projections.** `CALIB=v13b Rscript proyeccion_v13.R` (reads `cmip6_corregido.csv`, `tabla_dh.csv`, `area_glaciar_1955_2026.csv` and the ensemble; `NSET` sets how many parameter sets are projected, 30 by default) and writes `proyeccion_v13b.csv`.
7. **Sensitivity and figures.** `Rscript sensibilidad_v13b.R`, then `fig3_sca_v13b.R`, `figs_paper_v13b.R` and `figs_proyeccion.R` (with `IDIOMA=es|en`). The outputs of steps 2 to 6 must sit in the same folder as the script that reads them.

Steps 3, 4 and 6 are the expensive ones, because each parameter set is a complete daily
model run: the calibration repeats 24,000 runs and the reconstruction 633. The results
archived in `5_datos_resultados/` allow them to be skipped.

## Methodological notes

Decisions a reader may want to check, kept here rather than in the script headers.

- **Prescribed sublimation (v13b).** In v13 sublimation was not identifiable: its posterior (0.32 mm/d, 5–95 % range 0.02–0.90) was nearly as wide as the prior, and its correlations with the acceptance criteria were weak. Sublimation removes mass from the glacier but generates no runoff, so it only affects the mass balance, whose ±0.20 m w.e./a tolerance is too loose to constrain a term of about 116 mm/a, and pcor compensates for it. It is therefore prescribed from the independent COSIPY estimate on Olivares Alfa (166–213 mm/a) as 0.52 mm/d = 190 mm/a, an order of magnitude supported by Gascoin et al. (2013) and Ayala et al. (2017). The ranges of `fi` and `tt` were widened because both sat against their bounds in v13.
- **Δh ring allocation.** The 1955 ring is allocated in proportion to glacier area, the same rule the dynamics use. The 16.7 km² that Malmros et al. (2016) report for Olivares Alfa in 1955 and the annual outlines for 2016–2021 are therefore independent validation, not constraints. Both show that Olivares Alfa retreats about twice as fast as the module can produce, because Δh allocates in proportion to area and Alfa is anomalous.
- **Ice volume.** Imposing that the ring is exhausted in the inventory year makes the thickening factor negative, so it is clipped at zero and the whole volume loss is attributed to the frontal ring. This leaves the modelled volume of the inventory year 7.6 % below the field of Millan et al. (2022). The module is anchored on area, not volume; the manuscript states this.
- **Peak water.** The 21-year moving average has no valid value until ten years after the start, so its first valid point is not a peak. The historical run and the projection use different forcing and are not comparable in absolute value, so the peak is sought only within the projection and is conditional on the 1981–2014 climatology.
- **KGE′** throughout is the modified Kling-Gupta efficiency of Kling et al. (2012), with the ratio of coefficients of variation, not the original KGE of Gupta et al. (2009).
- **632 and not 633.** One behavioural set, with the glacier storage factor at the top of its range, overflows numerically when integrating the variable-area reconstruction and is excluded by the routine, which reports it. The reconstructed series are therefore computed over 632 sets.

## Sources and licences of the external data

Third-party data are redistributed clipped to the basin. Cite them according to their sources:

- **Streamflow at gauge 05706001 and CAMELS-CL series:** Dirección General de Aguas (DGA), via CAMELS-CL (Alvarez-Garreton et al., 2018).
- **Public glacier inventory:** Dirección General de Aguas (DGA, 2022).
- **ERA5-Land:** Muñoz-Sabater et al. (2021), Copernicus Climate Change Service.
- **CMIP6:** Eyring et al. (2016), under the licences of each modelling centre.
- **MODIS MOD10A1 version 6.1:** Hall and Riggs, NASA National Snow and Ice Data Center DAAC.
- **Ice thickness:** Millan et al. (2022).
- **Naturalized contrast series:** CONIC-BF (2008), Annex 13 of Addendum 1 of the Alto Maipo environmental impact assessment, in `entrega/5_datos_resultados/natur_altomaipo.csv`.

The HBV.IANIGLA model is the R package of Toum et al. (2021); what is published here is
its application to the basin, not the package.

## Licence

- **Code:** MIT licence, in `LICENSE`.
- **Data produced in this work:** CC BY 4.0 licence, in `LICENSE-DATA.md`.
- **Third-party data:** keep the licence of their source.
