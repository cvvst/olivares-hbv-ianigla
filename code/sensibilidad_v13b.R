# Sensitivity tests of the processing choices. The behavioural ensemble of v13b is
# evaluated against each variant, to report whether the result depends on the choice:
#  1. NDSI threshold of the observation: 0.4 (Hall et al., 1995) against 0.1.
#  2. Model snow water equivalent threshold for a band to count as covered: 5, 10, 20, 30 mm.
#  3. Limit on invalid pixels per day: 5, 10, 20, 30 %.
#  4. Snow reset above 5000 m every 1 April (Ayala et al., 2020): with and without.
# Metric: KGE' of Kling et al. (2012).
.a <- commandArgs(trailingOnly = FALSE); .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
if (length(.f)) setwd(dirname(normalizePath(.f)))   # run from anywhere
.p <- function(f) if (file.exists(f)) f else file.path("..", "results", f)
SOLO_FUNCIONES_V13B <- TRUE; source("calib_v13b.R")

beh <- read.csv("conjunto_comportamiento_v13b.csv")
NS <- as.integer(Sys.getenv("NSET", "150"))
if (nrow(beh) > NS) beh <- beh[round(seq(1, nrow(beh), length.out = NS)), ]
cat("sets usados:", nrow(beh), "\n")

kge12 <- function(s, o) {
  r <- cor(s, o); b <- mean(s) / mean(o)
  g <- (sd(s) / mean(s)) / (sd(o) / mean(o))
  1 - sqrt((r - 1)^2 + (b - 1)^2 + (g - 1)^2)
}
met <- function(s, o) c(KGE = kge12(s, o), NSE = 1 - sum((s - o)^2) / sum((o - mean(o))^2),
                        r = cor(s, o), RMSE = 100 * sqrt(mean((s - o)^2)),
                        BIAS = 100 * mean(s - o))

obs0 <- read.csv("modis/modis_sca_olivares.csv"); obs0$date <- as.Date(obs0$date)
mm0 <- meteo %>% filter(date >= as.Date("1999-04-01") & date <= as.Date("2019-03-31"))

# sca_sim with configurable snow water equivalent threshold and Z_RESET, without touching the original functions
sim_sca <- function(p, thr, zres, ko_) {
  f <- forcing(mm0, p["temp_grad"], p["precip_grad"], p["pet_grad"], p["pcor"], p["z_pmax"])
  ps_ <- p[PS]
  cov <- sapply(seq_len(nrow(basin)), function(i) {
    sn <- if (basin$mean_elev[i] > zres) {
      hy <- as.integer(format(mm0$date, "%Y")) - (as.integer(format(mm0$date, "%m")) < 4)
      dy <- doy_of(mm0$date)
      do.call(rbind, lapply(split(seq_along(mm0$date), hy),
        function(ix) snow_soil_s(f$tair[ix, i], f$precip[ix, i], dy[ix], 0, ps_)))
    } else snow_soil_s(f$tair[, i], f$precip[, i], doy_of(mm0$date), 0, ps_)
    (basin$soil_area_km2[i] * (sn[, "SWE"] > thr) + basin$ice_area_km2[i]) / basin$total_area_km2[i]
  })
  as.numeric(cov %*% (basin$total_area_km2 / sum(basin$total_area_km2)))[ko_]
}

filtra <- function(lim) {
  o <- obs0[obs0$frac_invalid <= lim, ]
  k <- match(o$date, mm0$date); o <- o[!is.na(k), ]; list(obs = o, ko = k[!is.na(k)])
}

fila <- function(etiqueta, thr, zres, lim, col) {
  d <- filtra(lim)
  S <- sapply(seq_len(nrow(beh)), function(i)
    sim_sca(unlist(beh[i, rownames(rng)]), thr, zres, d$ko))
  s <- apply(S, 1, median)
  c(list(variante = etiqueta, n_dias = nrow(d$obs)), as.list(round(met(s, d$obs[[col]]), 3)))
}

R <- list()
R[[length(R)+1]] <- fila("REFERENCIA: NDSI 0,4 | SWE 10 mm | nubes 10 % | reinicio 5000 m",
                         10, Z_RESET, 0.10, "sca_40")
R[[length(R)+1]] <- fila("NDSI 0,1 (filtro propio de MOD10A1)", 10, Z_RESET, 0.10, "sca_10")
for (t in c(5, 20, 30))
  R[[length(R)+1]] <- fila(sprintf("umbral de SWE del modelo = %d mm", t), t, Z_RESET, 0.10, "sca_40")
for (l in c(0.05, 0.20, 0.30))
  R[[length(R)+1]] <- fila(sprintf("limite de pixeles invalidos = %.0f %%", 100*l),
                           10, Z_RESET, l, "sca_40")
R[[length(R)+1]] <- fila("sin reinicio de nieve sobre 5.000 m", 10, 1e9, 0.10, "sca_40")

tab <- do.call(rbind, lapply(R, as.data.frame))
write.csv(tab, "sensibilidad_sca_v13b.csv", row.names = FALSE)
cat("\nSNOW-COVER SENSITIVITY (KGE' of Kling et al. 2012)\n\n")
print(tab, row.names = FALSE)

ref <- tab[1, ]
cat("\nDeviation from the reference:\n")
for (i in 2:nrow(tab))
  cat(sprintf("  %-52s dKGE' %+.3f | dBIAS %+.1f pp\n", tab$variante[i],
              tab$KGE[i] - ref$KGE, tab$BIAS[i] - ref$BIAS))
