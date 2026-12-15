# Calibration v7: v6 with ERA5-Land precipitation instead of CR2MET, and an 11-year warm-up.
SOLO_FUNCIONES <- TRUE; SOLO_FUNCIONES_V6 <- TRUE; source("calib_v6.R")
e <- read.csv("meteo_con_era5.csv"); e$Date <- as.Date(e$Date)
meteo$P <- e$P_era[match(meteo$date, e$Date)]
rng["pcor", ] <- c(0.6, 1.2)   # ERA5-Land overestimates at high elevation: downward correction allowed
m  <- meteo %>% filter(date >= as.Date("1981-04-01") & date <= as.Date("1991-03-31"))
q  <- qout %>% filter(date >= min(m$date) & date <= max(m$date))
cal <- q$date >= as.Date("1982-04-01") & q$date <= as.Date("1986-03-31")
val <- q$date >= as.Date("1986-04-01"); k82 <- q$date >= as.Date("1982-04-01")
mm <- meteo %>% filter(date >= as.Date("1999-04-01") & date <= as.Date("2019-03-31"))
ko <- match(obs$date, mm$date)
if (!exists("SOLO_FUNCIONES_V7")) {
  n_run <- as.integer(Sys.getenv("NRUN", "12000")); set.seed(2039)
  ps <- NULL
  while (is.null(ps) || nrow(ps) < n_run) {
    x <- sapply(rownames(rng), function(k) runif(n_run, rng[k, 1], rng[k, 2]))
    x <- x[x[, "k0"] > x[, "k1"] & x[, "k1"] > x[, "k2"] & x[, "uzl"] > x[, "perc"], , drop = FALSE]
    ps <- rbind(ps, x)
  }
  ps <- ps[seq_len(n_run), ]
  res <- do.call(rbind, parallel::mclapply(seq_len(n_run), function(i) eval_set(ps[i, ]), mc.cores = 2))
  write.csv(cbind(ps, res), Sys.getenv("OUT", "param_sets_v7.csv"), row.names = FALSE); cat("done\n")
}
