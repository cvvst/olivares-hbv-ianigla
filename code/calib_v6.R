# Calibration v6: v5 plus a total-precipitation correction factor (pcor). In HBV.IANIGLA
# sfcf corrects snowfall only, so it saturated against its upper bound; pcor corrects total
# precipitation, as in Toum et al. (2025) and Ayala et al. (2020).
SOLO_FUNCIONES <- TRUE
source("calib_v5.R")

rng["sfcf", ] <- c(1.0, 1.3)          # gauge undercatch for snowfall
rng <- rbind(rng, pcor = c(1.0, 1.8)) # correction of total precipitation

forcing <- function(m, lt, lp, lpet, pcor = 1) list(
  precip = do.call(cbind, lapply(basin$mean_elev, function(z) Precip_model(1, m$P * pcor, z_station, z, lp))),
  tair   = do.call(cbind, lapply(basin$mean_elev, function(z) Temp_model(1, m$T, z_station, z, lt))),
  pet    = do.call(cbind, lapply(basin$mean_elev, function(z) Temp_model(1, m$PET, z_station, z, lpet))))

# pass pcor to the three functions that call forcing(), without duplicating their code
for (fn in c("run_model2", "sca_sim", "glacier_mb")) {
  f <- get(fn)
  b <- deparse(body(f))
  b <- gsub('p\\["pet_grad"\\]\\)', 'p["pet_grad"], p["pcor"])', b)
  body(f) <- parse(text = paste(b, collapse = "\n"))[[1]]
  assign(fn, f)
}

if (!exists("SOLO_FUNCIONES_V6")) {
  n_run <- as.integer(Sys.getenv("NRUN", "16000")); set.seed(2031)
  ps <- NULL
  while (is.null(ps) || nrow(ps) < n_run) {
    x <- sapply(rownames(rng), function(k) runif(n_run, rng[k, 1], rng[k, 2]))
    x <- x[x[, "k0"] > x[, "k1"] & x[, "k1"] > x[, "k2"] & x[, "uzl"] > x[, "perc"], , drop = FALSE]
    ps <- rbind(ps, x)
  }
  ps <- ps[seq_len(n_run), ]
  res <- do.call(rbind, parallel::mclapply(seq_len(n_run), function(i) eval_set(ps[i, ]),
                                           mc.cores = as.integer(Sys.getenv("CORES", "2"))))
  write.csv(cbind(ps, res), Sys.getenv("OUT", "param_sets_v6.csv"), row.names = FALSE); cat("done\n")
}
