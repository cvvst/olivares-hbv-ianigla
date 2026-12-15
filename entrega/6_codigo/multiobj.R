# Multi-objective HBV.IANIGLA calibration for the Olivares River (gauge 05706001).
# Differences from calib_natural.R: rock glaciers (DGA inventory, 8.5 km2) treated as soil
# rather than clean ice; snow water equivalent in unglacierized bands above 5000 m reset to
# zero every 1 April (Ayala et al., 2020); and glacier mass balance 2010-2019 computed for
# each set, comparable with Hugonnet et al. (2021).
suppressMessages(library(parallel))
source("calib_natural.R")                       # rangos, forzantes, KGE12, NSE, periodos
basin <- read.csv("basin_05706001_sin_rocosos.csv")
# sfcf widened to 1.0-2.0: water-balance closure (Q/P = 1.05 in 1982-1991, natural
# regime) and the CR2MET underestimate at altitude (Ayala et al., 2020; Alvarez-Garreton et al., 2018)
rng["sfcf", ] <- c(1.0, 2.0)
Z_RESET <- 5000

snow_reset <- function(tair, precip, par, dates) {
  hy <- as.integer(format(dates, "%Y")) - (as.integer(format(dates, "%m")) < 4)
  do.call(rbind, lapply(split(seq_along(dates), hy), function(ix)
    SnowGlacier_HBV(1, cbind(tair[ix], precip[ix]), c(0, 2), par)))
}

run_model2 <- function(p, mm = m, out_bands = FALSE) {
  f <- forcing(mm, p["temp_grad"], p["precip_grad"], p["pet_grad"])
  ps_ <- p[c("sfcf","tr","tt","fm")]; pi_ <- c(ps_, p[c("fi","fic")])
  n <- nrow(basin); snow <- ice <- soil <- vector("list", n)
  for (i in 1:n) {
    snow[[i]] <- if (basin$mean_elev[i] > Z_RESET) snow_reset(f$tair[, i], f$precip[, i], ps_, mm$date) else
                 SnowGlacier_HBV(1, cbind(f$tair[, i], f$precip[, i]), c(0, 2), ps_)
    ice[[i]]  <- SnowGlacier_HBV(1, cbind(f$tair[, i], f$precip[, i]), c(20, 1, basin$rel_ice[i]), pi_)
    soil[[i]] <- Soil_HBV(1, cbind(snow[[i]][, 5], f$pet[, i]), c(0, basin$rel_soil[i]), p[c("fc","lp","beta")])
  }
  soil_d <- Reduce(`+`, lapply(soil, `[`, , 1))
  ice_d  <- Reduce(`+`, lapply(ice, `[`, , 9))
  ice_swe <- Reduce(`+`, lapply(1:n, function(i) ice[[i]][, 3] * basin$rel_ice[i] / sum(basin$rel_ice)))
  rq <- Routing_HBV(1, FALSE, as.matrix(soil_d), c(0, 0, 0), p[c("k0","k1","k2","uzl","perc")])
  rg <- Glacier_Disch(1, cbind(ice_swe, ice_d), 0, p[c("KGmin","dKG","AG")])
  ts <- UH(1, rq[, 1], p["bmax"]); tg <- UH(1, rg[, 1], p["bmax"])
  out <- cbind(total = ts + tg, soil = ts, glacier = tg)
  if (out_bands) attr(out, "bands") <- list(snow = snow, ice = ice, f = f)
  out
}

# glacier-wide specific mass balance (m w.e./a), weighted by ice area
glacier_mb <- function(p, d0 = as.Date("2008-04-01"), a = as.Date("2010-01-01"), b = as.Date("2019-12-31")) {
  mm <- meteo %>% filter(date >= d0 & date <= b)
  f <- forcing(mm, p["temp_grad"], p["precip_grad"], p["pet_grad"])
  pi_ <- c(p[c("sfcf","tr","tt","fm")], p[c("fi","fic")])
  gl <- which(basin$ice_area_km2 > 0); w <- basin$ice_area_km2[gl] / sum(basin$ice_area_km2[gl])
  k <- mm$date >= a
  cum <- sapply(gl, function(i) sum(SnowGlacier_HBV(1, cbind(f$tair[k, i], f$precip[k, i]),
                                       c(0, 1, basin$rel_ice[i]), pi_)[, 7]))
  sum(cum * w) / 1000 / (as.numeric(b - a + 1) / 365.25)
}

if (sys.nframe() == 0 && !exists("NO_MAIN")) {
  n_run <- as.integer(Sys.getenv("NRUN", "10000")); set.seed(2026)
  ps <- NULL
  while (is.null(ps) || nrow(ps) < n_run) {
    x <- sapply(rownames(rng), function(k) runif(n_run, rng[k, 1], rng[k, 2]))
    x <- x[x[, "k0"] > x[, "k1"] & x[, "k1"] > x[, "k2"] & x[, "uzl"] > x[, "perc"], , drop = FALSE]
    ps <- rbind(ps, x)
  }
  ps <- ps[seq_len(n_run), ]
  val <- q$date >= as.Date("1986-04-01"); k82 <- q$date >= as.Date("1982-04-01")
  res <- mclapply(seq_len(n_run), function(i) {
    p <- ps[i, ]; o <- run_model2(p)
    c(kge_cal = KGE12(o[cal, "total"], q$obs[cal]), kge_val = KGE12(o[val, "total"], q$obs[val]),
      frac_glac = sum(o[k82, "glacier"]) / sum(o[k82, "total"]), mb_2010_2019 = glacier_mb(p))
  }, mc.cores = 2)
  res <- do.call(rbind, res)
  out <- cbind(ps, res); write.csv(out, Sys.getenv("OUT", "param_sets_multiobj.csv"), row.names = FALSE)
  cat("done\n")
}
