# Calibration v13b: sublimation prescribed at 0.52 mm/d from the independent COSIPY
# estimate instead of calibrated, and wider ranges for tt and fi. See the README for why.
.a <- commandArgs(trailingOnly = FALSE); .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
if (length(.f)) setwd(dirname(normalizePath(.f)))   # run from anywhere
.p <- function(f) if (file.exists(f)) f else file.path("..", "results", f)
SOLO_FUNCIONES_V13 <- TRUE; source("calib_v13.R")

SUBL_FIJO <- as.numeric(Sys.getenv("SUBL", "0.52"))
rng["subl", ] <- c(SUBL_FIJO, SUBL_FIJO)
rng["fi", ]   <- c(2.0, 8.0)
rng["tt", ]   <- c(-1.0, 3.5)
cat(sprintf("v13b: subl prescrita en %.2f mm/d (%.0f mm/a); fi [%.1f, %.1f]; tt [%.1f, %.1f]\n",
            SUBL_FIJO, 365 * SUBL_FIJO, rng["fi", 1], rng["fi", 2], rng["tt", 1], rng["tt", 2]))

if (!exists("SOLO_FUNCIONES_V13B")) {
n_run <- as.integer(Sys.getenv("NRUN", "24000")); set.seed(2062)
libres <- setdiff(rownames(rng), "subl")
ps <- NULL
while (is.null(ps) || nrow(ps) < n_run) {
  x <- sapply(rownames(rng), function(k)
    if (k == "subl") rep(SUBL_FIJO, n_run) else runif(n_run, rng[k, 1], rng[k, 2]))
  x <- x[x[, "k0"] > x[, "k1"] & x[, "k1"] > x[, "k2"] & x[, "uzl"] > x[, "perc"], , drop = FALSE]
  ps <- rbind(ps, x)
}
ps <- ps[seq_len(n_run), ]
res <- do.call(rbind, parallel::mclapply(seq_len(n_run), function(i) eval_set(ps[i, ]),
               mc.cores = as.integer(Sys.getenv("CORES", "2"))))
write.csv(cbind(ps, res), Sys.getenv("OUT", "param_sets_v13b.csv"), row.names = FALSE)
cat("done\n")
}
