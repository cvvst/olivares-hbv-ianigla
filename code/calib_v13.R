# Calibration v13: v11 plus sublimation (subl) and a ceiling on the precipitation lapse
# rate (z_pmax). Reproduces the 14 recorded metrics of conjunto_comportamiento_v13b.csv
# to within 5.6e-13; see verificar_calibracion_v13b.R. Without a C++ compiler the exact R
# translations of the .cpp files are used (force with Sys.setenv(SNOW_R = "1")).
if (Sys.getenv("SNOW_R") == "1" || !nzchar(Sys.which("g++")))
  assignInNamespace("sourceCpp", function(file, ...) source(sub("\\.cpp$", ".R", file), local = globalenv()), "Rcpp")

SOLO_FUNCIONES <- TRUE; SOLO_FUNCIONES_V6 <- TRUE; SOLO_FUNCIONES_V7 <- TRUE; SOLO_FUNCIONES_V11 <- TRUE
source("calib_v11.R")                   # chain v3 -> v5 -> v6 -> v7 -> v11 (data, periods, metrics)
Rcpp::sourceCpp("snow_sublim.cpp")      # replaces snow_soil_s / snow_ice_s of snow_seasonal.cpp

rng <- rbind(rng, subl = c(0, 1.0), z_pmax = c(3800, 4800))
rng["tt", ] <- c(-1, 2); rng["fm", ] <- c(1.5, 5); rng["fi", ] <- c(3, 8)

forcing <- function(m, lt, lp, lpet, pcor = 1, z_pmax = Inf) list(
  precip = do.call(cbind, lapply(basin$mean_elev, function(z) Precip_model(1, m$P * pcor, z_station, min(z, z_pmax), lp))),
  tair   = do.call(cbind, lapply(basin$mean_elev, function(z) Temp_model(1, m$T, z_station, z, lt))),
  pet    = do.call(cbind, lapply(basin$mean_elev, function(z) Temp_model(1, m$PET, z_station, z, lpet))))
fz    <- function(mm, p) forcing(mm, p["temp_grad"], p["precip_grad"], p["pet_grad"], p["pcor"], p["z_pmax"])
ps_of <- function(p) p[c("sfcf","tr","tt","fm","alpha","subl")]
pi_of <- function(p) p[c("sfcf","tr","tt","fm","fi","alpha","subl")]

snow_reset <- function(tair, precip, par, dates) {
  hy <- as.integer(format(dates, "%Y")) - (as.integer(format(dates, "%m")) < 4); dy <- doy_of(dates)
  do.call(rbind, lapply(split(seq_along(dates), hy), function(ix) snow_soil_s(tair[ix], precip[ix], dy[ix], 0, par)))
}
snow_band <- function(i, f, ps_, dates) if (basin$mean_elev[i] > Z_RESET) snow_reset(f$tair[, i], f$precip[, i], ps_, dates) else
  snow_soil_s(f$tair[, i], f$precip[, i], doy_of(dates), 0, ps_)

# streamflow (mm/d): 10 warm-up years plus 1981-1991, discarding the warm-up
run_model2 <- function(p, mm = m) {
  f <- fz(mm, p); dy <- doy_of(mm$date); ps_ <- ps_of(p); pi_ <- pi_of(p)
  n <- nrow(basin); soil_d <- ice_d <- ice_swe <- 0
  for (i in 1:n) {
    sn <- snow_band(i, f, ps_, mm$date)
    ic <- snow_ice_s(f$tair[, i], f$precip[, i], dy, 20, basin$rel_ice[i], pi_)
    so <- Soil_HBV(1, cbind(sn[, 5], f$pet[, i]), c(0, basin$rel_soil[i]), p[c("fc","lp","beta")])
    soil_d <- soil_d + so[, 1]; ice_d <- ice_d + ic[, 9]; ice_swe <- ice_swe + ic[, 3] * basin$rel_ice[i] / sum(basin$rel_ice)
  }
  rq <- Routing_HBV(1, FALSE, as.matrix(soil_d), c(0, 0, 0), p[c("k0","k1","k2","uzl","perc")])
  rg <- Glacier_Disch(1, cbind(ice_swe, ice_d), 0, p[c("KGmin","dKG","AG")])
  ts <- UH(1, rq[, 1], p["bmax"]); tg <- UH(1, rg[, 1], p["bmax"])
  o <- cbind(total = ts + tg, soil = ts, glacier = tg)
  if (identical(mm, m)) o <- o[(nrow(o) - N0 + 1):nrow(o), , drop = FALSE]
  o
}
# glacier-wide specific mass balance 2010-2019 (m w.e./a), weighted by ice area
glacier_mb <- function(p, d0 = as.Date("2008-04-01"), a = as.Date("2010-01-01"), b = as.Date("2019-12-31")) {
  m2 <- meteo %>% filter(date >= d0 & date <= b); f <- fz(m2, p)
  k <- m2$date >= a; dy <- doy_of(m2$date[k]); pi_ <- pi_of(p)
  gl <- which(basin$ice_area_km2 > 0); w <- basin$ice_area_km2[gl] / sum(basin$ice_area_km2[gl])
  cum <- sapply(gl, function(i) sum(snow_ice_s(f$tair[k, i], f$precip[k, i], dy, 0, basin$rel_ice[i], pi_)[, 7]))
  sum(cum * w) / 1000 / (as.numeric(b - a + 1) / 365.25)
}
# simulated snow-covered fraction on the MODIS dates, 1999-2019
sca_sim <- function(p, thr = 10) {
  f <- fz(mm, p); ps_ <- ps_of(p)
  cov <- sapply(seq_len(nrow(basin)), function(i) (As[i] * (snow_band(i, f, ps_, mm$date)[, 3] > thr) + Ai[i]) / A[i])
  list(basin = as.numeric(cov %*% (A / sum(A))), bands = cov)
}
# mass-balance profile by elevation band (mm w.e./a), hydrological years 2014-2020;
# gradient = slope of the linear fit over the 4250-4950 m bands (mm/100 m)
mb_perfil <- function(p, a = as.Date("2014-04-01"), b = as.Date("2021-03-31")) {
  m2 <- meteo %>% filter(date >= a & date <= b); f <- fz(m2, p); dy <- doy_of(m2$date); pi_ <- pi_of(p)
  gl <- which(basin$ice_area_km2 > 0)
  mb <- sapply(gl, function(i) sum(snow_ice_s(f$tair[, i], f$precip[, i], dy, 0, basin$rel_ice[i], pi_)[, 7])) /
        (as.numeric(b - a + 1) / 365.25)
  z <- basin$mean_elev[gl]; k <- z >= 4250 & z <= 4950
  c(mb_grad = unname(coef(lm(mb[k] ~ z[k]))[2]) * 100, mb_4250 = mb[z == 4250], mb_4950 = mb[z == 4950])
}

eval_set_v11 <- eval_set
eval_set <- function(p) c(eval_set_v11(p), mb_perfil(p))

if (!exists("SOLO_FUNCIONES_V13")) {
  # the seed of the original v13 run (calibrated subl) was not recorded.
  n_run <- as.integer(Sys.getenv("NRUN", "24000")); set.seed(as.integer(Sys.getenv("SEED", "2061")))
  ps <- NULL
  while (is.null(ps) || nrow(ps) < n_run) {
    x <- sapply(rownames(rng), function(k) runif(n_run, rng[k, 1], rng[k, 2]))
    x <- x[x[, "k0"] > x[, "k1"] & x[, "k1"] > x[, "k2"] & x[, "uzl"] > x[, "perc"], , drop = FALSE]
    ps <- rbind(ps, x)
  }
  ps <- ps[seq_len(n_run), ]
  res <- do.call(rbind, parallel::mclapply(seq_len(n_run), function(i) eval_set(ps[i, ]),
                 mc.cores = if (.Platform$OS.type == "windows") 1 else as.integer(Sys.getenv("CORES", "2"))))
  write.csv(cbind(ps, res), Sys.getenv("OUT", "param_sets_v13.csv"), row.names = FALSE); cat("done\n")
}
