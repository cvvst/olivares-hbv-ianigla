# Contribution of bare-ice melt, snowmelt and rainfall (v7, ERA5-Land + pcor, 11-year warm-up)
.a <- commandArgs(trailingOnly = FALSE); .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
if (length(.f)) setwd(dirname(normalizePath(.f)))   # run from anywhere
.p <- function(f) if (file.exists(f)) f else file.path("..", "results", f)
SOLO_FUNCIONES <- TRUE; SOLO_FUNCIONES_V6 <- TRUE; SOLO_FUNCIONES_V7 <- TRUE; SOLO_FUNCIONES_V8 <- TRUE; SOLO_FUNCIONES_V10 <- TRUE; SOLO_FUNCIONES_V11 <- TRUE; SOLO_FUNCIONES_V13B <- TRUE; source("calib_v13b.R")
beh <- read.csv("conjunto_comportamiento_v13b.csv")
mf <- meteo %>% filter(date >= as.Date("1981-04-01") & date <= as.Date("2026-03-31"))
sp <- mf %>% filter(date <= as.Date("1991-03-31")); sp$date <- sp$date - 3652
mx <- rbind(sp, mf); n <- nrow(mf); dy <- doy_of(mx$date)
comp_run <- function(p) {
  f <- forcing(mx, p["temp_grad"], p["precip_grad"], p["pet_grad"], p["pcor"], p["z_pmax"])
  ps_ <- p[c("sfcf","tr","tt","fm","alpha","subl")]; pi_ <- p[c("sfcf","tr","tt","fm","fi","alpha","subl")]
  ice <- snow <- rain <- 0
  for (i in seq_len(nrow(basin))) {
    s <- snow_band(i, f, ps_, mx$date); g <- snow_ice_s(f$tair[, i], f$precip[, i], dy, 20, basin$rel_ice[i], pi_)
    rs <- basin$rel_soil[i]; ri <- basin$rel_ice[i]
    ice <- ice + g[, "Mice"] * ri; snow <- snow + s[, "Msnow"] * rs + g[, "Msnow"] * ri; rain <- rain + s[, "Prain"] * rs + g[, "Prain"] * ri
  }
  cbind(ice = tail(ice, n), snow = tail(snow, n), rain = tail(rain, n))
}
res <- parallel::mclapply(seq_len(nrow(beh)), function(i) comp_run(unlist(beh[i, rownames(rng)])), mc.cores = 2)
arr <- simplify2array(res)
saveRDS(list(date = mf$date, comp = arr, best = which.max(beh$kge_cal)), "componentes_v13b.rds")
hy <- as.integer(format(mf$date, "%Y")) - (as.integer(format(mf$date, "%m")) < 4)
tot <- apply(arr, c(2, 3), sum); frac <- sweep(tot, 2, colSums(tot), "/")
print(round(t(apply(frac, 1, quantile, c(.05, .5, .95))), 3))
for (per in list(c(1982, 1990), c(1992, 2009), c(2010, 2019), c(2020, 2025))) {
  k <- hy >= per[1] & hy <= per[2]; tt <- apply(arr[k, , ], c(2, 3), sum); fr <- sweep(tt, 2, colSums(tt), "/")
  cat(per, ": hielo", round(100 * quantile(fr["ice", ], c(.05, .5, .95))), "| nieve", round(100 * median(fr["snow", ])), "| lluvia", round(100 * median(fr["rain", ])), "\n")
}
