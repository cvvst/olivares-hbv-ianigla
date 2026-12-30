# Projections 2026-2100 with coupled VARIABLE glacier area (dynamic Delta-h).
# Each hydrological year: run the model with that year's band areas, compute the mass
# balance of the glacierized area, add dV = -MB/1000 * A_ice / 0.9 to the cumulative lost
# volume, and interpolate next year's areas in tabla_dh.csv. Forcing: cmip6_corregido.csv,
# 12 models x 3 SSPs, daily 2015-2100, bias-corrected by Quantile Delta Mapping
# (Cannon et al., 2015). Output: proyeccion_v13.csv.
.a <- commandArgs(trailingOnly = FALSE); .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
if (length(.f)) setwd(dirname(normalizePath(.f)))   # run from anywhere
.p <- function(f) if (file.exists(f)) f else file.path("..", "results", f)
VER <- Sys.getenv("CALIB", "v13")
SOLO_FUNCIONES_V13 <- TRUE; source("calib_v13.R")

beh_f <- sprintf("conjunto_comportamiento_%s.csv", VER)
if (!file.exists(beh_f)) stop("falta ", beh_f)
beh <- read.csv(beh_f)
NSET <- as.integer(Sys.getenv("NSET", "30"))
if (nrow(beh) > NSET) beh <- beh[round(seq(1, nrow(beh), length.out = NSET)), ]
cat("sets usados:", nrow(beh), "de", VER, "\n")

# tabla_dh.csv starts from the 2026 state left by the historical reconstruction
# (estado_2026.npz), so there is no already-lost volume to discount.
VP0 <- 0
hist_dh <- read.csv(.p("area_glaciar_1955_2026.csv"))
cat(sprintf("glacier area at the start of the projection (2026): %.1f km2\n",
            hist_dh$area_km2[hist_dh$anio == 2026]))

tab <- read.csv("tabla_dh.csv")
bcols <- grep("^b[0-9]+$", names(tab), value = TRUE)
bidx <- as.integer(sub("^b", "", bcols))
AT <- sum(basin$total_area_km2)
V0 <- max(tab$vol_km3)
# ice area per band for a given cumulative lost volume
areas_de <- function(vp) {
  vp <- min(max(vp, 0), max(tab$vol_perdido_km3))
  a <- sapply(bcols, function(cc) approx(tab$vol_perdido_km3, tab[[cc]], vp, rule = 2)$y)
  out <- numeric(nrow(basin)); out[bidx] <- a; out
}

pr <- read.csv("cmip6_corregido.csv"); pr$date <- as.Date(pr$date)
pr$hy <- as.integer(format(pr$date, "%Y")) - (as.integer(format(pr$date, "%m")) < 4)
modelos <- sort(unique(pr$modelo)); escen <- sort(unique(pr$escenario))
if (nzchar(Sys.getenv("MODELOS"))) modelos <- strsplit(Sys.getenv("MODELOS"), ",")[[1]]
cat("models:", length(modelos), "| escenarios:", paste(escen, collapse = " "), "\n")

# warm-up: last 10 years of the observed record, before each projection
hist10 <- meteo %>% filter(date >= as.Date("2016-04-01") & date <= as.Date("2026-03-31"))

una_proy <- function(mm_fut, p) {
  mx <- rbind(hist10[, c("date", "T", "P", "PET")], mm_fut[, c("date", "T", "P", "PET")])
  n_sp <- nrow(hist10)
  f <- forcing(mx, p["temp_grad"], p["precip_grad"], p["pet_grad"], p["pcor"], p["z_pmax"])
  dy <- doy_of(mx$date); ps_ <- p[PS]; pi_ <- p[PI]
  GL <- which(basin$ice_area_km2 > 0)
  # per-band states, independent of area
  SN <- lapply(seq_len(nrow(basin)), function(i) snow_band(i, f, ps_, mx$date))
  IC <- vector("list", nrow(basin))
  for (i in GL) IC[[i]] <- snow_ice_s(f$tair[, i], f$precip[, i], dy, 20, 1, pi_)
  SO <- lapply(seq_len(nrow(basin)), function(i)
    Soil_HBV(1, cbind(SN[[i]][, "Total"], f$pet[, i]), c(0, 1), p[c("fc","lp","beta")]))

  hy <- as.integer(format(mx$date, "%Y")) - (as.integer(format(mx$date, "%m")) < 4)
  anios <- sort(unique(hy)); anios <- anios[anios >= min(mm_fut$hy)]
  vp <- VP0; res <- list()          # starts from the 2026 state, not the 2019 inventory
  Ai <- areas_de(vp)
  soil_d <- ice_d <- ice_swe <- numeric(length(hy))
  mice <- msnow <- prain <- numeric(length(hy))
  # warm-up with the current area
  for (t in sort(unique(hy))) {
    k <- which(hy == t)
    wi <- Ai / AT; ws <- (basin$total_area_km2 - Ai) / AT
    wt <- sum(wi)
    for (i in seq_len(nrow(basin))) {
      soil_d[k] <- soil_d[k] + SO[[i]][k, 1] * ws[i]
      if (i %in% GL && wi[i] > 0) {
        ice_d[k]   <- ice_d[k]   + IC[[i]][k, "Total"] * wi[i]
        ice_swe[k] <- ice_swe[k] + IC[[i]][k, "SWE"] * wi[i] / max(wt, 1e-12)
        mice[k]    <- mice[k]    + IC[[i]][k, "Mice"]  * wi[i]
        msnow[k]   <- msnow[k]   + IC[[i]][k, "Msnow"] * wi[i]
        prain[k]   <- prain[k]   + IC[[i]][k, "Prain"] * wi[i]
      }
    }
    if (t >= min(mm_fut$hy)) {
      # mass balance of this year's glacierized area and update of the lost volume
      mb <- sum(sapply(GL, function(i) sum(IC[[i]][k, "Cum"]) * Ai[i])) / max(sum(Ai), 1e-12)
      a_km2 <- sum(Ai)
      dV <- -mb / 1000 * (a_km2 * 1e6) / 0.9 / 1e9        # km3 of ice
      res[[length(res) + 1]] <- data.frame(hy = t, area_hielo_km2 = a_km2,
                                           mb_mm = mb, vol_perdido = vp)
      if (dV > 0) vp <- vp + dV
      Ai <- areas_de(vp)
    }
  }
  rq <- Routing_HBV(1, FALSE, as.matrix(soil_d), c(0, 0, 0), p[c("k0","k1","k2","uzl","perc")])
  rg <- Glacier_Disch(1, cbind(ice_swe, ice_d), 0, p[c("KGmin","dKG","AG")])
  q  <- UH(1, rq[, 1], p["bmax"]) + UH(1, rg[, 1], p["bmax"])
  d <- do.call(rbind, res)
  k2 <- hy >= min(mm_fut$hy)
  agg <- function(v) tapply(v[k2], hy[k2], sum)
  cbind(d, q_mm = as.numeric(agg(q))[match(d$hy, as.integer(names(agg(q))))],
        hielo_mm = as.numeric(agg(mice))[match(d$hy, as.integer(names(agg(mice))))],
        nieve_mm = as.numeric(agg(msnow))[match(d$hy, as.integer(names(agg(msnow))))])
}

OUT <- list()
for (mo in modelos) for (es in escen) {
  mf <- pr %>% filter(modelo == mo, escenario == es, hy >= 2026, hy <= 2099) %>%
    arrange(date)
  if (nrow(mf) < 365 * 50) next
  L <- parallel::mclapply(seq_len(nrow(beh)), function(i)
    try(una_proy(mf, unlist(beh[i, rownames(rng)])), silent = TRUE), mc.cores = 2)
  L <- L[sapply(L, is.data.frame)]
  if (!length(L)) next
  a <- Reduce(`+`, lapply(L, function(x) x[, c("area_hielo_km2","q_mm","hielo_mm","nieve_mm")])) / length(L)
  OUT[[paste(mo, es)]] <- cbind(modelo = mo, escenario = es, hy = L[[1]]$hy, a)
  cat(sprintf("%-18s %-9s  Q %.0f->%.0f mm/a | area %.1f->%.1f km2 | hielo %.0f%%->%.0f%%\n",
    mo, es, mean(head(a$q_mm, 10)), mean(tail(a$q_mm, 10)),
    head(a$area_hielo_km2, 1), tail(a$area_hielo_km2, 1),
    100 * mean(head(a$hielo_mm, 10) / head(a$q_mm, 10)),
    100 * mean(tail(a$hielo_mm, 10) / tail(a$q_mm, 10))))
}
res <- do.call(rbind, OUT)
write.csv(res, sprintf("proyeccion_%s.csv", VER), row.names = FALSE)
cat("\nguardado proyeccion_", VER, ".csv\n", sep = "")
