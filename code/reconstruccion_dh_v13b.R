# Reconstruction 1981-2026 with glacier area varying in time.
# In HBV.IANIGLA the state of the snow and ice module does not depend on area; area only
# scales the output. Each band is therefore run once and the yearly area weights are
# applied when aggregating. This is exact, not an approximation. Weights come from
# area_bandas_1955_2026.csv (Delta-h module).
.a <- commandArgs(trailingOnly = FALSE); .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
if (length(.f)) setwd(dirname(normalizePath(.f)))   # run from anywhere
.p <- function(f) if (file.exists(f)) f else file.path("..", "results", f)
SOLO_FUNCIONES <- TRUE; SOLO_FUNCIONES_V6 <- TRUE; SOLO_FUNCIONES_V7 <- TRUE
SOLO_FUNCIONES_V8 <- TRUE; SOLO_FUNCIONES_V10 <- TRUE; SOLO_FUNCIONES_V11 <- TRUE
SOLO_FUNCIONES_V13B <- TRUE; source("calib_v13b.R")

beh <- read.csv("conjunto_comportamiento_v13b.csv")
ab  <- read.csv(.p("area_bandas_1955_2026.csv"))
AT  <- sum(basin$total_area_km2)

mf <- meteo %>% filter(date >= as.Date("1981-04-01") & date <= as.Date("2026-03-31"))
sp <- meteo %>% filter(date >= as.Date("1981-04-01") & date <= as.Date("1991-03-31"))
sp$date <- sp$date - 3652
mx <- rbind(sp, mf); n <- nrow(mf)
kk <- seq.int(nrow(mx) - n + 1, nrow(mx))
hy <- as.integer(format(mf$date, "%Y")) - (as.integer(format(mf$date, "%m")) < 4)

# weight matrix: one row per day, one column per band
pesos <- function(col) {
  w <- reshape(ab[, c("anio", "elev_band", col)], idvar = "anio",
               timevar = "elev_band", direction = "wide")
  rownames(w) <- w$anio; w$anio <- NULL
  w <- as.matrix(w)[, order(as.integer(sub(".*\\.", "", colnames(w))))]
  w <- w / AT                                   # fraction of the basin area
  w[as.character(pmin(pmax(hy, 1955), 2026)), , drop = FALSE]
}
W_ICE  <- pesos("ice_area_km2")
W_SOIL <- pesos("soil_area_km2")
stopifnot(nrow(W_ICE) == n, ncol(W_ICE) == nrow(basin))
cat(sprintf("ice area: %.1f km2 in 1982 -> %.1f km2 in 2025\n",
            AT * sum(W_ICE[1, ]), AT * sum(W_ICE[n, ])))

una <- function(i) {
  p <- unlist(beh[i, rownames(rng)])
  f <- forcing(mx, p["temp_grad"], p["precip_grad"], p["pet_grad"], p["pcor"], p["z_pmax"])
  dy <- doy_of(mx$date)
  ps_ <- p[c("sfcf","tr","tt","fm","alpha","subl")]
  pi_ <- p[c("sfcf","tr","tt","fm","fi","alpha","subl")]
  soil_d <- ice_d <- ice_swe <- numeric(n)
  mice <- msnow <- prain <- numeric(n)
  wi_tot <- rowSums(W_ICE)
  for (j in seq_len(nrow(basin))) {
    sn <- snow_band(j, f, ps_, mx$date)
    so <- Soil_HBV(1, cbind(sn[, 5], f$pet[, j]), c(0, 1), p[c("fc","lp","beta")])
    soil_d <- soil_d + so[kk, 1] * W_SOIL[, j]
    if (basin$ice_area_km2[j] > 0) {
      ic <- snow_ice_s(f$tair[, j], f$precip[, j], dy, 20, 1, pi_)
      ice_d  <- ice_d  + ic[kk, "Total"] * W_ICE[, j]
      ice_swe <- ice_swe + ic[kk, "SWE"] * W_ICE[, j] / pmax(wi_tot, 1e-12)
      mice   <- mice   + ic[kk, "Mice"]  * W_ICE[, j]
      msnow  <- msnow  + ic[kk, "Msnow"] * W_ICE[, j]
      prain  <- prain  + ic[kk, "Prain"] * W_ICE[, j]
    }
  }
  rq <- Routing_HBV(1, FALSE, as.matrix(soil_d), c(0, 0, 0), p[c("k0","k1","k2","uzl","perc")])
  rg <- Glacier_Disch(1, cbind(ice_swe, ice_d), 0, p[c("KGmin","dKG","AG")])
  ts <- UH(1, rq[, 1], p["bmax"]); tg <- UH(1, rg[, 1], p["bmax"])
  cbind(total = ts + tg, glacier = tg, mice = mice, msnow = msnow, prain = prain)
}

L <- parallel::mclapply(seq_len(nrow(beh)), una, mc.cores = 3)
ok_set <- sapply(L, function(x) is.matrix(x) && nrow(x) == n && all(is.finite(x)))
if (any(!ok_set)) cat(sprintf(
  "excluidos %d de %d sets por desborde numerico en Glacier_Disch (AG alto): %s\n",
  sum(!ok_set), length(ok_set), paste(which(!ok_set), collapse = ", ")))
L <- L[ok_set]
cat("sets utiles:", length(L), "\n")

sims <- do.call(cbind, lapply(L, function(x) x[, "total"]))
glac <- do.call(cbind, lapply(L, function(x) x[, "glacier"]))
saveRDS(list(date = mf$date, sims = sims, glac = glac), "reconstruccion_dh_v13b.rds")

k_ <- AT * 1e3 / 86400
qo <- left_join(data.frame(date = mf$date), qout, by = "date")
ok <- tapply(!is.na(qo$obs), hy, mean) >= 0.9
an <- data.frame(hy = as.integer(names(ok)),
  obs = tapply(qo$obs, hy, mean, na.rm = TRUE) * k_,
  sim_med = sapply(split(seq_along(hy), hy), function(ix) median(colMeans(sims[ix, ]))) * k_,
  sim_p05 = sapply(split(seq_along(hy), hy), function(ix) quantile(colMeans(sims[ix, ]), .05)) * k_,
  sim_p95 = sapply(split(seq_along(hy), hy), function(ix) quantile(colMeans(sims[ix, ]), .95)) * k_,
  P = tapply(mf$P, hy, mean) * 365.25, ok = ok)
an$dif <- an$sim_med - an$obs
write.csv(an, "anual_obs_vs_natural_dh_v13b.csv", row.names = FALSE)

# contributions with variable area
comp <- function(nm) sapply(L, function(x) tapply(x[, nm], hy, sum))
MI <- comp("mice"); MS <- comp("msnow"); PR <- comp("prain")
SO <- sapply(L, function(x) tapply(x[, "total"] - x[, "glacier"], hy, sum))
tot <- MI + MS + PR + SO
fr <- function(X) t(apply(X / tot, 1, quantile, c(.05, .5, .95)))
cat("\nBARE-ICE CONTRIBUTION, with variable glacier area\n")
res <- data.frame(hy = as.integer(rownames(MI)))
for (nm in c("hielo", "nieve_gl", "lluvia_gl")) res[[nm]] <- NA
fi <- fr(MI); res$hielo <- fi[, 2]; res$hielo_p05 <- fi[, 1]; res$hielo_p95 <- fi[, 3]
res$area_hielo_km2 <- AT * rowSums(W_ICE[match(res$hy, hy), , drop = FALSE])
# The series are also saved per parameter set: they allow checking whether a trend holds
# WITHIN each ensemble member and not only in the median, which is what is defensible
# when the p05-p95 ranges of two periods overlap.
saveRDS(list(hy = as.integer(rownames(MI)), mice = MI, total = tot),
        "componentes_dh_v13b_por_set.rds")
write.csv(res, "aporte_hielo_dh_v13b.csv", row.names = FALSE)
for (p in list(c(1982,1990), c(1992,2009), c(2010,2019), c(2020,2025))) {
  s <- res$hy >= p[1] & res$hy <= p[2]
  cat(sprintf("  %d-%d: hielo %4.1f %% (%.1f-%.1f) | area %5.1f km2 | Q nat %5.2f m3/s\n",
    p[1], p[2], 100*mean(res$hielo[s]), 100*mean(res$hielo_p05[s]), 100*mean(res$hielo_p95[s]),
    mean(res$area_hielo_km2[s]), mean(an$sim_med[an$hy >= p[1] & an$hy <= p[2]])))
}
cat("\ncaudal natural 2018-2025 (m3/s):\n")
print(round(setNames(an$sim_med[an$hy >= 2018], an$hy[an$hy >= 2018]), 2))
