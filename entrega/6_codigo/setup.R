suppressMessages({library(HBV.IANIGLA); library(dplyr); library(readr)})
src <- "src"
e <- new.env(); suppressWarnings(load(file.path(src, ".RData"), envir = e))
meteo <- read_csv(file.path(src, "Entradas/meteo_05706001_dia.csv"), show_col_types = FALSE) %>% rename(date = Date) %>% mutate(date = as.Date(date)); basin <- as.data.frame(e$basin)
qout <- read_csv(file.path(src, "Entradas/qout_05706001_dia.csv"), show_col_types = FALSE) %>% rename(obs = Q)
z_station <- mean(basin$mean_elev)
area_m2 <- sum(basin$total_area_km2) * 1e6
param_range2 <- e$param_range2; param_range <- e$param_range
param_opt_orig <- e$param_opt
KGE12 <- function(s, o){ k <- !is.na(s) & !is.na(o); s <- s[k]; o <- o[k]
  r <- cor(s, o); b <- mean(s)/mean(o); g <- (sd(s)/mean(s))/(sd(o)/mean(o)); 1 - sqrt((r-1)^2+(b-1)^2+(g-1)^2)}
NSE <- function(s, o){ k <- !is.na(s) & !is.na(o); 1 - sum((s[k]-o[k])^2)/sum((o[k]-mean(o[k]))^2)}
forcing <- function(m, lt, lp, lpet) list(
  precip = do.call(cbind, lapply(basin$mean_elev, function(z) Precip_model(1, m$P, z_station, z, lp))),
  tair   = do.call(cbind, lapply(basin$mean_elev, function(z) Temp_model(1, m$T, z_station, z, lt))),
  pet    = do.call(cbind, lapply(basin$mean_elev, function(z) Temp_model(1, m$PET, z_station, z, lpet))))
