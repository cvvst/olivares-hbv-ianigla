# Simulated snow-covered area (by band) against MODIS MOD10A1, 2000-02-24 to 2019-03-31
suppressMessages(library(parallel))
source("multiobj.R")
obs <- read.csv("modis/modis_sca_olivares.csv"); obs$date <- as.Date(obs$date)
obs <- obs[obs$frac_invalid <= 0.10, ]
mm <- meteo %>% filter(date >= as.Date("1999-04-01") & date <= as.Date("2019-03-31"))
ko <- match(obs$date, mm$date); obs <- obs[!is.na(ko), ]; ko <- ko[!is.na(ko)]
A <- basin$total_area_km2; As <- basin$soil_area_km2; Ai <- basin$ice_area_km2

sca_sim <- function(p, thr = 10) {
  f <- forcing(mm, p["temp_grad"], p["precip_grad"], p["pet_grad"]); ps_ <- p[c("sfcf","tr","tt","fm")]
  cov <- sapply(seq_len(nrow(basin)), function(i) {
    swe <- if (basin$mean_elev[i] > Z_RESET) snow_reset(f$tair[, i], f$precip[, i], ps_, mm$date)[, 3] else
           SnowGlacier_HBV(1, cbind(f$tair[, i], f$precip[, i]), c(0, 2), ps_)[, 3]
    (As[i] * (swe > thr) + Ai[i]) / A[i]          # hielo descubierto se ve como nieve en MODIS (NDSI alto)
  })
  list(basin = as.numeric(cov %*% (A / sum(A))), bands = cov)
}
sca_metrics <- function(s, o) c(sca_kge = KGE12(s, o), sca_r = cor(s, o), sca_bias = mean(s - o))

if (sys.nframe() == 0 && !exists("NO_MAIN")) {
  x <- read.csv("param_sets_multiobj_sfcf2.csv"); x$id <- seq_len(nrow(x))
  x <- x[x$mb_2010_2019 >= -0.85 & x$mb_2010_2019 <= -0.45 | rank(-x$kge_cal) <= 500, ]
  res <- do.call(rbind, mclapply(seq_len(nrow(x)), function(i) {
    s <- sca_sim(unlist(x[i, rownames(rng)]))$basin[ko]; sca_metrics(s, obs$sca_40) }, mc.cores = 2))
  write.csv(cbind(x, res), "param_sets_multiobj_sca.csv", row.names = FALSE); cat("done\n")
}
