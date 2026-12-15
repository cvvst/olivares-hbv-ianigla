# HBV.IANIGLA calibration for the Olivares River (gauge 05706001) under natural regime,
# before the Alfalfal diversion. Warm-up 1981-04-01/1982-03-31, calibration to 1986-03-31,
# validation to 1991-03-31. Single continuous run; parameter order follows HBV.IANIGLA.
suppressMessages(library(parallel))
source("setup.R"); source("IANIGLA HBV.R")

rng <- rbind(                 # fuente
  sfcf  = c(1.0, 1.6),        # Toum et al. 2025 (Pcor); Ayala et al. 2020 (+50 %)
  tr    = c(-0.5, 0.5),       # Toum et al. 2025
  tt    = c(0.0, 2.0),        # Toum et al. 2025
  fm    = c(2.0, 4.0),        # Toum et al. 2025
  fc    = c(10, 1200),        # Toum et al. 2025
  lp    = c(0.1, 0.9),        # Toum et al. 2025
  beta  = c(1.0, 10.0),       # Toum et al. 2025
  k0    = c(0.01, 0.1),       # Toum et al. 2025
  k1    = c(0.005, 0.01),     # Toum et al. 2025
  k2    = c(0.002, 0.008),    # Toum et al. 2025
  uzl   = c(2.0, 5.0),        # Toum et al. 2025
  perc  = c(0.0, 2.0),        # Toum et al. 2025
  bmax  = c(1.0, 10.0),       # Toum et al. 2025
  KGmin = c(0.1, 0.9),        # Toum et al. 2025
  dKG   = c(0.1, 0.9),        # Toum et al. 2025
  AG    = c(10, 1000),        # Toum et al. 2025
  fi    = c(5.0, 7.0),        # Toum et al. 2025
  fic   = c(0.1, 0.4),        # Toum et al. 2025 (inactive: every band treated as clean ice)
  temp_grad   = c(-7.0, -5.0),# Toum et al. 2025; Ayala et al. 2020 usa -6.5
  precip_grad = c(2.0, 3.0),  # %/100 m; a ratio of 2-3 between ~1550 and ~4000 m (Ayala et al. 2020, citing Falvey & Garreaud 2007; Viale et al. 2011)
  pet_grad    = c(-0.3, 0.0)  # mm/100 m; PET (Hargreaves) decreases with temperature
)
write.csv(data.frame(param = rownames(rng), min = rng[, 1], max = rng[, 2]), "rangos_parametros.csv", row.names = FALSE)

m  <- meteo %>% filter(date >= as.Date("1981-04-01") & date <= as.Date("1991-03-31"))
q  <- qout %>% filter(date >= min(m$date) & date <= max(m$date))
q  <- left_join(data.frame(date = m$date), q, by = "date")
cal <- q$date >= as.Date("1982-04-01") & q$date <= as.Date("1986-03-31")

run_model <- function(p, mm = m) {
  f <- forcing(mm, p["temp_grad"], p["precip_grad"], p["pet_grad"])
  glacio_hydrological_hbv(basin, f$tair, f$precip, f$pet,
    param_snow = p[c("sfcf","tr","tt","fm")],
    param_ice  = c(p[c("sfcf","tr","tt","fm")], p[c("fi","fic")]),   # snow on ice = same physics as snow on soil
    param_soil = p[c("fc","lp","beta")],
    param_route = p[c("k0","k1","k2","uzl","perc")],
    param_route_ice = p[c("KGmin","dKG","AG")],
    param_tf = p["bmax"])
}

if (sys.nframe() == 0 && !exists("NO_MAIN")) {
  n_run <- as.integer(Sys.getenv("NRUN", "10000")); set.seed(2026)
  # rejection sampling: Routing_HBV requires 1 > K0 > K1 > K2 and UZL > PERC
  ps <- NULL
  while (is.null(ps) || nrow(ps) < n_run) {
    x <- sapply(rownames(rng), function(k) runif(n_run, rng[k, 1], rng[k, 2]))
    x <- x[x[, "k0"] > x[, "k1"] & x[, "k1"] > x[, "k2"] & x[, "uzl"] > x[, "perc"], , drop = FALSE]
    ps <- rbind(ps, x)
  }
  ps <- ps[seq_len(n_run), ]
  gof <- (mclapply(seq_len(n_run), function(i) {
    out <- run_model(ps[i, ]); KGE12(out[cal, "total"], q$obs[cal]) }, mc.cores = 2)); if (any(sapply(gof, inherits, "try-error"))) print(gof[[1]])
  gof <- unlist(gof); ps <- cbind(ps, kge_cal = gof)
  write.csv(ps, "param_sets_natural.csv", row.names = FALSE)
  cat("Best calibration KGE:", round(max(gof, na.rm = TRUE), 3), "\n")
}
