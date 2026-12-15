# Calibration v11: ERA5-Land precipitation with a calibrated pcor factor; CR2MET temperature
# and PET to 2019-12-31 and bias-corrected ERA5-Land thereafter; 11-year warm-up.
SOLO_FUNCIONES <- TRUE; SOLO_FUNCIONES_V6 <- TRUE; SOLO_FUNCIONES_V7 <- TRUE; source("calib_v7.R")

nv <- read.csv("meteo_empalme_1981_2026.csv"); nv$Date <- as.Date(nv$Date)
meteo <- data.frame(date = nv$Date, T = nv$T, P = nv$P, PET = nv$PET)

m0 <- meteo %>% filter(date >= as.Date("1981-04-01") & date <= as.Date("1991-03-31"))
sp <- m0; sp$date <- sp$date - 3652
m  <- rbind(sp, m0)                 # calentamiento + periodo natural
N0 <- nrow(m0)
q  <- qout %>% filter(date >= min(m0$date) & date <= max(m0$date))
cal <- q$date >= as.Date("1982-04-01") & q$date <= as.Date("1986-03-31")
val <- q$date >= as.Date("1986-04-01"); k82 <- q$date >= as.Date("1982-04-01")

rm2 <- run_model2
run_model2 <- function(p, mm = m, ...) {
  o <- rm2(p, mm = mm, ...)
  if (identical(mm, m)) o <- o[(nrow(o) - N0 + 1):nrow(o), , drop = FALSE]  # discard the warm-up
  o
}
mm <- meteo %>% filter(date >= as.Date("1999-04-01") & date <= as.Date("2019-03-31"))
ko <- match(obs$date, mm$date)

if (!exists("SOLO_FUNCIONES_V11")) {
  n_run <- as.integer(Sys.getenv("NRUN", "20000")); set.seed(2051)
  ps <- NULL
  while (is.null(ps) || nrow(ps) < n_run) {
    x <- sapply(rownames(rng), function(k) runif(n_run, rng[k, 1], rng[k, 2]))
    x <- x[x[, "k0"] > x[, "k1"] & x[, "k1"] > x[, "k2"] & x[, "uzl"] > x[, "perc"], , drop = FALSE]
    ps <- rbind(ps, x)
  }
  ps <- ps[seq_len(n_run), ]
  res <- do.call(rbind, parallel::mclapply(seq_len(n_run), function(i) eval_set(ps[i, ]), mc.cores = 2))
  write.csv(cbind(ps, res), Sys.getenv("OUT", "param_sets_v11.csv"), row.names = FALSE); cat("done\n")
}
