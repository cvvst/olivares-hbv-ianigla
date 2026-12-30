# Data and code: non-natural streamflow and glacier contribution in the Olivares River (central Andes of Chile)

Supporting material for the article by Macarena Pérez-Cuevas, Tomás Pérez-Cuevas and
Claudio Bravo, submitted to *Cold Regions Science and Technology*. It contains the
application of the HBV.IANIGLA glacio-hydrological model to the Olivares River basin
(DGA gauge 05706001, 541.6 km²), the input data, the model results and the scripts that
recompute the figures reported in the article.

## Contents

| Folder | What it holds |
|---|---|
| `code/` | Monte Carlo / GLUE calibration (`calib_v13b.R` and the chain it loads: `setup.R`, `calib_natural.R`, `multiobj.R`, `sca_eval.R`, `calib_v3.R` to `calib_v13.R`; the `snow_seasonal` and `snow_sublim` routines in C++ and in R), the 1981–2025 reconstruction with variable glacier area, the Δh module, CMIP6 bias correction, projections, sensitivity tests and figures. Includes the prepared inputs: daily forcing (`meteo_*.csv`, `src/inputs/`), MODIS snow cover by band (`modis/`), the ice layer (`geod/`) and the bias-corrected CMIP6 forcing (`cmip6_corregido.csv.gz`) |
| `results/` | Model results: the behavioural ensemble (633 parameter sets), reconstructed annual series, ice contribution, melt and streamflow per parameter set (`componentes_dh_v13b_por_set.rds`), ice area and volume 1955–2026, mass balance and projections. `FUENTES.md` describes each file |
| `model_setup/` | Daily CR2MET forcing 1981–2019, observed streamflow, the elevation-band discretization and its raster (`basin_05706001.tif`, 29 m grid) |
| `input_data/` | Daily streamflow at gauge 05706001, the basin polygon, layers of the public glacier inventory, basin and drainage network (`study_area/`), and CAMELS-CL streamflow and precipitation series for the Olivares (05706001) and the Colorado (05705001) |
| `CMIP6/` | Daily precipitation and temperature from twelve CMIP6 models (historical, SSP1-2.6, SSP2-4.5 and SSP5-8.5) around the basin |
| `glacier_outlines/` | Annual outlines of the Olivares Alfa glacier, 2016–2021 (one zip per year) |
| `ice_thickness/` | Ice thickness of Millan et al. (2022) clipped to the basin |
| `cosipy_summary/` | Mass balance and sublimation by elevation band simulated with COSIPY on Olivares Alfa |

## Dependencies

The versions the code was run with; other recent ones should work.

- **R 4.5** with `HBV.IANIGLA` (0.2.6), `Rcpp` (1.1), `dplyr` (1.2) and `readr` (2.2). The figures also use `ggplot2`, `tidyr` and `patchwork`. A C++ compiler (Rtools on Windows) is optional: without it, `calib_v13.R` uses the R translations of `snow_seasonal.cpp` and `snow_sublim.cpp`, which give identical results (also forced with `SNOW_R=1`). `parallel` spreads the calibration over `CORES` processes (outside Windows only).
- **Python 3.12** with `numpy` (1.26), `pandas` (2.2), `geopandas` (1.0), `shapely` (2.0), `rasterio` (1.3), `matplotlib` (3.10) and `scipy` (1.13). `cmip6_extraer.py` also needs `xarray` and `netCDF4`.

## Use

The scripts resolve their paths from their own location, so they can be launched from anywhere:
a terminal, an IDE's run button or a double click. Files produced by an earlier step are looked up
first in `code/` and then in `results/`, so the archived results are found without copying them.

### Full chain (from `code/`)

1. **Ice layer and Fig. 1.** `python regen_hielo.py` rebuilds `geod/gl_hielo.shp` from the inventory and the band raster. `IDIOMA=es python fig1_mapa.py` (or `IDIOMA=en`) writes `figuras/<language>/Fig1_area_estudio.png` and `.pdf`.
2. **Δh module.** In order: `python delta_h_prep.py` (`px_hielo.npz`, `glaciares_clase.csv`); `python delta_h.py` (`estado_1955.npz`); unzip each `../glacier_outlines/<year>-*.zip` into `contornos_claudio/<year>/`; `python delta_h_serie.py` (`area_bandas_1955_2026.csv`, `area_glaciar_1955_2026.csv`, `estado_2026.npz`); `python delta_h_tabla.py` (`tabla_dh.csv`).
3. **Calibration.** `Rscript calib_v13b.R` samples 24,000 sets with a fixed seed (`NRUN`, `CORES` and `OUT` as environment variables) and writes `param_sets_v13b.csv`. `Rscript filtrar_conjunto.R` then applies the three acceptance criteria (KGE' of daily streamflow in calibration >= 0.65; mass balance 2010-2019 within -0.65 +/- 0.20 m w.e./a; KGE' of daily snow cover >= 0.60) and writes the 633 behavioural sets to `conjunto_comportamiento_v13b.csv`, which is also archived in `results/`. `Rscript verificar_calibracion_v13b.R [n_sets|todos] [n_processes]` checks that the code reproduces the recorded metrics of that ensemble without repeating the full sampling.
4. **Reconstruction.** `Rscript reconstruccion_dh_v13b.R` runs the ensemble with the per-band areas from step 2 and writes `anual_obs_vs_natural_dh_v13b.csv`, `aporte_hielo_dh_v13b.csv`, `componentes_dh_v13b_por_set.rds` and `reconstruccion_dh_v13b.rds`. `Rscript componentes_v13b.R` writes `componentes_v13b.rds`.
5. **CMIP6 forcing.** `python cmip6_extraer.py` (reads `../CMIP6/*.zip`), `python cmip6_corregir.py`, `python cmip6_historico.py` and `python cmip6_pet_fix.py`. To skip this step, just decompress `cmip6_corregido.csv.gz`.
6. **Projections.** `CALIB=v13b Rscript proyeccion_v13.R` (reads `cmip6_corregido.csv`, `tabla_dh.csv`, `area_glaciar_1955_2026.csv` and the ensemble; `NSET` sets how many parameter sets are projected, 30 by default) and writes `proyeccion_v13b.csv`.
7. **Sensitivity and figures.** `Rscript sensibilidad_v13b.R`, then `fig3_sca_v13b.R`, `figs_paper_v13b.R` and `figs_proyeccion.R` (with `IDIOMA=es|en`). The outputs of steps 2 to 6 are read from `code/` if present and from `results/` otherwise, so a figure can be redrawn from the archived results without running the chain.

The chain is not strictly linear. The Delta-h module of step 2 needs the simulated annual mass
balance (`mb_anual_v13b.csv`), which is itself a model output, so the published areas come from
running the model once and feeding its mass balance back into the Delta-h module. The archived
`mb_anual_v13b.csv` in `results/` is that output, and the scripts read it from there.

Steps 3, 4 and 6 are the expensive ones, because each parameter set is a complete daily
model run: the calibration repeats 24,000 runs and the reconstruction 633. The results
archived in `results/` allow them to be skipped.

## Sources and licences of the external data

Third-party data are redistributed clipped to the basin. Cite them according to their sources:

- **Streamflow at gauge 05706001 and CAMELS-CL series:** Dirección General de Aguas (DGA), via CAMELS-CL (Alvarez-Garreton et al., 2018).
- **Public glacier inventory:** Dirección General de Aguas (DGA, 2022).
- **ERA5-Land:** Muñoz-Sabater et al. (2021), Copernicus Climate Change Service.
- **CMIP6:** Eyring et al. (2016), under the licences of each modelling centre.
- **MODIS MOD10A1 version 6.1:** Hall and Riggs, NASA National Snow and Ice Data Center DAAC.
- **Ice thickness:** Millan et al. (2022).
- **Naturalized contrast series:** CONIC-BF (2008), Annex 13 of Addendum 1 of the Alto Maipo environmental impact assessment, in `results/natur_altomaipo.csv`.

The HBV.IANIGLA model is the R package of Toum et al. (2021); what is published here is
its application to the basin, not the package.

## Licence

- **Code:** MIT licence, in `LICENSE`.
- **Data produced in this work:** CC BY 4.0 licence, in `LICENSE-DATA.md`.
- **Third-party data:** keep the licence of their source.
