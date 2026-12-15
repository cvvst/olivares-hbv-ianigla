# Snow and ice routines of v13 with sublimation (R translation of snow_sublim.cpp), used
# when no C++ compiler is available; results are identical (verificar_calibracion_v13b.R).
#   snow_soil_s: p = sfcf, tr, tt, fm, alpha[, subl]
#   snow_ice_s : p = sfcf, tr, tt, fm, fi, alpha[, subl]
# Sublimation is a constant rate (mm/d) applied after snowfall and melt: over snow it is
# limited by the available snow water equivalent, over bare ice it is removed in full. It
# removes mass but generates no runoff.
sfac_r <- function(doy, alpha) 1 + 0.5 * alpha * sin(2 * pi * (doy - 264) / 365)
snow_soil_s <- function(T, P, doy, SWE0, p) {
  p <- unname(as.numeric(p)); sub <- if (length(p) >= 6) p[6] else 0
  n <- length(T); out <- matrix(0, n, 5); SWE <- SWE0; s <- sfac_r(doy, p[5])
  for (i in seq_len(n)) {
    if (T[i] > p[2]) { Prain <- P[i]; Psnow <- 0 } else { Prain <- 0; Psnow <- P[i] * p[1] }
    Msnow <- 0
    if (T[i] > p[3] && SWE != 0) Msnow <- min((T[i] - p[3]) * p[4] * s[i], SWE)
    SWE <- SWE + Psnow - Msnow
    SWE <- SWE - min(sub, SWE)
    out[i, ] <- c(Prain, Psnow, SWE, Msnow, Msnow + Prain)
  }
  colnames(out) <- c("Prain", "Psnow", "SWE", "Msnow", "Total"); out
}
snow_ice_s <- function(T, P, doy, SWE0, rel, p) {
  p <- unname(as.numeric(p)); sub <- if (length(p) >= 7) p[7] else 0
  n <- length(T); out <- matrix(0, n, 10); SWE <- SWE0; s <- sfac_r(doy, p[6])
  for (i in seq_len(n)) {
    if (T[i] > p[2]) { Prain <- P[i]; Psnow <- 0 } else { Prain <- 0; Psnow <- P[i] * p[1] }
    Msnow <- 0; Mice <- 0
    if (T[i] > p[3]) { if (SWE == 0) Mice <- (T[i] - p[3]) * p[5] * s[i] else Msnow <- min((T[i] - p[3]) * p[4] * s[i], SWE) }
    Mtot <- Msnow + Mice; SWE <- SWE + Psnow - Msnow
    if (SWE > 0) { S <- min(sub, SWE); SWE <- SWE - S } else S <- sub
    out[i, ] <- c(Prain, Psnow, SWE, Msnow, Mice, Mtot, Psnow - Mtot - S, Mtot + Prain, (Mtot + Prain) * rel, S)
  }
  colnames(out) <- c("Prain", "Psnow", "SWE", "Msnow", "Mice", "Mtot", "Cum", "Total", "TotScal", "Subl"); out
}
