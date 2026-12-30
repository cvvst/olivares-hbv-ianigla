# Checks that the calibration chain reproduces the v13b Monte Carlo calibration: with seed
# 2062 the sampling of calib_v13b.R regenerates the 24,000 sets and the 633 recorded
# behavioural sets are among them, and eval_set() recomputes their 14 recorded metrics.
# Usage: Rscript verificar_calibracion_v13b.R [n_sets|todos] [n_processes]
.a <- commandArgs(trailingOnly = FALSE); .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
if (length(.f)) setwd(dirname(normalizePath(.f)))   # run from anywhere
.p <- function(f) if (file.exists(f)) f else file.path("..", "results", f)
args <- commandArgs(TRUE); NS <- if (length(args) >= 1) args[1] else "todos"; NP <- if (length(args) >= 2) as.integer(args[2]) else 1
SOLO_FUNCIONES_V13B <- TRUE; source("calib_v13b.R")
beh <- read.csv("conjunto_comportamiento_v13b.csv")
met <- c("kge_cal","kge_val","frac_glac","mb_2010_2019","sca_kge","sca_kge_z1","sca_kge_z2","sca_kge_z3",
         "sca_sesgo_z1","sca_sesgo_z2","sca_sesgo_z3","mb_grad","mb_4250","mb_4950")

# (1) sampling
set.seed(2062); n_run <- 24000; ps <- NULL
while (is.null(ps) || nrow(ps) < n_run) {
  x <- sapply(rownames(rng), function(k) if (k == "subl") rep(SUBL_FIJO, n_run) else runif(n_run, rng[k, 1], rng[k, 2]))
  x <- x[x[, "k0"] > x[, "k1"] & x[, "k1"] > x[, "k2"] & x[, "uzl"] > x[, "perc"], , drop = FALSE]
  ps <- rbind(ps, x)
}
ps <- ps[seq_len(n_run), ]
# the CSV stores 15 digits: compared with a relative tolerance of 1e-10
B <- as.matrix(beh[, rownames(rng)])
pos <- sapply(seq_len(nrow(B)), function(i) {
  j <- which.min(abs(ps[, "fc"] - B[i, "fc"]))
  if (max(abs(ps[j, ] - B[i, ]) / pmax(abs(B[i, ]), 1e-9)) < 1e-10) j else NA })
cat(sprintf("(1) sets de comportamiento encontrados en el muestreo con semilla 2062: %d de %d (posición máxima %d de %d)\n",
            sum(!is.na(pos)), nrow(beh), max(pos, na.rm = TRUE), n_run))

# (2) metrics
idx <- if (NS == "todos") seq_len(nrow(beh)) else seq_len(min(as.integer(NS), nrow(beh)))
f1 <- function(i) eval_set(unlist(beh[i, rownames(rng)]))[met]
R <- if (NP > 1) {
  cl <- parallel::makeCluster(NP); on.exit(parallel::stopCluster(cl))
  parallel::clusterEvalQ(cl, { SOLO_FUNCIONES_V13B <- TRUE; suppressMessages(source("calib_v13b.R")); NULL })
  parallel::clusterExport(cl, c("beh", "met", "f1"))
  do.call(rbind, parallel::parLapply(cl, idx, f1))
} else do.call(rbind, lapply(idx, f1))
D <- abs(R - as.matrix(beh[idx, met])); rel <- D / pmax(abs(as.matrix(beh[idx, met])), 1)
cat(sprintf("(2) sets recomputed: %d | maximum absolute difference %.3g, relative %.3g\n", length(idx), max(D, na.rm = TRUE), max(rel, na.rm = TRUE)))
print(signif(apply(D, 2, max, na.rm = TRUE), 3))
write.csv(data.frame(set = idx, R), "verificacion_v13b_recalculado.csv", row.names = FALSE)
cat(if (max(rel, na.rm = TRUE) < 1e-9) "OK: the calibration reproduces v13b\n" else "FALLA: no reproduce v13b\n")
