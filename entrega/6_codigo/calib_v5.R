# Calibration v5: v4 with the reference elevation of the forcing corrected to 3690 m.
# southern-hemisphere phase (maximum around 21 December); alpha = C0,a / C0 in [0, 1] keeps the factor positive all year.
NO_MAIN <- TRUE
source("calib_v3.R")
Rcpp::sourceCpp("snow_seasonal.cpp")
# Reference elevation of the CR2MET forcing = area-weighted basin mean (CAMELS-CL mean_elev),
# not the plain mean of the bands (3800 m) used in the original code.
z_station <- 3689.965
rng <- rbind(rng, alpha = c(0, 1))
doy_of <- function(d) as.integer(format(d, "%j"))

snow_reset <- function(tair, precip, par, dates) {
  hy <- as.integer(format(dates, "%Y")) - (as.integer(format(dates, "%m")) < 4); dy <- doy_of(dates)
  do.call(rbind, lapply(split(seq_along(dates), hy), function(ix) snow_soil_s(tair[ix], precip[ix], dy[ix], 0, par)))
}
snow_band <- function(i, f, ps_, dates) if (basin$mean_elev[i] > Z_RESET) snow_reset(f$tair[, i], f$precip[, i], ps_, dates) else
  snow_soil_s(f$tair[, i], f$precip[, i], doy_of(dates), 0, ps_)

run_model2 <- function(p, mm = m) {
  f <- forcing(mm, p["temp_grad"], p["precip_grad"], p["pet_grad"]); dy <- doy_of(mm$date)
  ps_ <- p[c("sfcf","tr","tt","fm","alpha")]; pi_ <- p[c("sfcf","tr","tt","fm","fi","alpha")]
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
  cbind(total = ts + tg, soil = ts, glacier = tg)
}
glacier_mb <- function(p, d0 = as.Date("2008-04-01"), a = as.Date("2010-01-01"), b = as.Date("2019-12-31")) {
  m2 <- meteo %>% filter(date >= d0 & date <= b); f <- forcing(m2, p["temp_grad"], p["precip_grad"], p["pet_grad"])
  k <- m2$date >= a; dy <- doy_of(m2$date[k]); pi_ <- p[c("sfcf","tr","tt","fm","fi","alpha")]
  gl <- which(basin$ice_area_km2 > 0); w <- basin$ice_area_km2[gl] / sum(basin$ice_area_km2[gl])
  cum <- sapply(gl, function(i) sum(snow_ice_s(f$tair[k, i], f$precip[k, i], dy, 0, basin$rel_ice[i], pi_)[, 7]))
  sum(cum * w) / 1000 / (as.numeric(b - a + 1) / 365.25)
}
sca_sim <- function(p, thr = 10) {
  f <- forcing(mm, p["temp_grad"], p["precip_grad"], p["pet_grad"]); ps_ <- p[c("sfcf","tr","tt","fm","alpha")]
  cov <- sapply(seq_len(nrow(basin)), function(i) (As[i] * (snow_band(i, f, ps_, mm$date)[, 3] > thr) + Ai[i]) / A[i])
  list(basin = as.numeric(cov %*% (A / sum(A))), bands = cov)
}

if (!exists("SOLO_FUNCIONES")) {
n_run <- as.integer(Sys.getenv("NRUN", "12000")); set.seed(2029)
ps <- NULL
while (is.null(ps) || nrow(ps) < n_run) {
  x <- sapply(rownames(rng), function(k) runif(n_run, rng[k, 1], rng[k, 2]))
  x <- x[x[, "k0"] > x[, "k1"] & x[, "k1"] > x[, "k2"] & x[, "uzl"] > x[, "perc"], , drop = FALSE]
  ps <- rbind(ps, x)
}
ps <- ps[seq_len(n_run), ]
res <- do.call(rbind, parallel::mclapply(seq_len(n_run), function(i) eval_set(ps[i, ]), mc.cores = 2))
write.csv(cbind(ps, res), Sys.getenv("OUT", "param_sets_v5.csv"), row.names = FALSE); cat("done\n")
}
