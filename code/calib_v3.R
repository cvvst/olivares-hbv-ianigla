# Calibration v3: streamflow (1982-1991), geodetic mass balance (2010-2019) and MODIS
# snow-covered area by elevation zone (2000-2019). Precipitation lapse rate 0-2 %/100 m.
suppressMessages(library(parallel))
source("sca_eval.R")
rng["precip_grad", ] <- c(0, 2)
zonas <- cut(basin$mean_elev, c(0, 3000, 4000, 7000), labels = c("z1", "z2", "z3"))
obs_zone <- sapply(levels(zonas), function(z) {
  b <- basin$elev_band[zonas == z]; b <- b[paste0("b", b, "_n") %in% names(obs)]
  n <- as.matrix(obs[paste0("b", b, "_n")]); s <- as.matrix(obs[paste0("b", b, "_sca")])
  rowSums(n * s) / pmax(rowSums(n), 1) })
sim_zone <- function(bands) sapply(levels(zonas), function(z) { k <- zonas == z; as.numeric(bands[, k, drop = FALSE] %*% (A[k] / sum(A[k]))) })

eval_set <- function(p) {
  o <- run_model2(p); s <- sca_sim(p); sz <- sim_zone(s$bands[ko, ])
  c(kge_cal = KGE12(o[cal, "total"], q$obs[cal]), kge_val = KGE12(o[val, "total"], q$obs[val]),
    frac_glac = sum(o[k82, "glacier"]) / sum(o[k82, "total"]), mb_2010_2019 = glacier_mb(p),
    sca_kge = KGE12(s$basin[ko], obs$sca_40),
    setNames(sapply(1:3, function(j) KGE12(sz[, j], obs_zone[, j])), paste0("sca_kge_", levels(zonas))),
    setNames(sapply(1:3, function(j) mean(sz[, j] - obs_zone[, j])), paste0("sca_sesgo_", levels(zonas))))
}
val <- q$date >= as.Date("1986-04-01"); k82 <- q$date >= as.Date("1982-04-01")

if (sys.nframe() == 0) {
  n_run <- as.integer(Sys.getenv("NRUN", "12000")); set.seed(2027)
  ps <- NULL
  while (is.null(ps) || nrow(ps) < n_run) {
    x <- sapply(rownames(rng), function(k) runif(n_run, rng[k, 1], rng[k, 2]))
    x <- x[x[, "k0"] > x[, "k1"] & x[, "k1"] > x[, "k2"] & x[, "uzl"] > x[, "perc"], , drop = FALSE]
    ps <- rbind(ps, x)
  }
  ps <- ps[seq_len(n_run), ]
  res <- do.call(rbind, mclapply(seq_len(n_run), function(i) eval_set(ps[i, ]), mc.cores = 2))
  write.csv(cbind(ps, res), Sys.getenv("OUT", "param_sets_v3.csv"), row.names = FALSE); cat("done\n")
}
