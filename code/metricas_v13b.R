.a <- commandArgs(trailingOnly = FALSE); .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
if (length(.f)) setwd(dirname(normalizePath(.f)))   # run from anywhere
.p <- function(f) if (file.exists(f)) f else file.path("..", "results", f)
SOLO_FUNCIONES <- TRUE; SOLO_FUNCIONES_V6 <- TRUE; SOLO_FUNCIONES_V7 <- TRUE
SOLO_FUNCIONES_V8 <- TRUE; SOLO_FUNCIONES_V10 <- TRUE; SOLO_FUNCIONES_V11 <- TRUE; SOLO_FUNCIONES_V13B <- TRUE; source("calib_v13b.R")
b <- read.csv("conjunto_comportamiento_v13b.csv"); A <- sum(basin$total_area_km2) * 1e3 / 86400
S <- do.call(cbind, parallel::mclapply(seq_len(nrow(b)), function(i) run_model2(unlist(b[i, rownames(rng)]))[, "total"], mc.cores = 2)) * A
sm <- apply(S, 1, median); o <- q$obs * A
kge12 <- function(s,oo){k<-!is.na(oo)&!is.na(s);s<-s[k];oo<-oo[k];r<-cor(s,oo);bb<-mean(s)/mean(oo);g<-(sd(s)/mean(s))/(sd(oo)/mean(oo));1-sqrt((r-1)^2+(bb-1)^2+(g-1)^2)}
nse <- function(s,oo){k<-!is.na(oo)&!is.na(s);1-sum((s[k]-oo[k])^2)/sum((oo[k]-mean(oo[k]))^2)}
bi <- function(s,oo){k<-!is.na(oo)&!is.na(s);100*(mean(s[k])-mean(oo[k]))/mean(oo[k])}
c0 <- q$date < as.Date("1986-04-01"); v0 <- !c0
hy <- as.integer(format(q$date,"%Y")) - (as.integer(format(q$date,"%m")) < 4)
nok <- tapply(!is.na(o), hy, mean); yrs <- as.integer(names(nok))[nok >= .9 & as.integer(names(nok)) %in% 1982:1990]
oa <- sapply(yrs, function(y) mean(o[hy==y], na.rm=TRUE)); sa <- sapply(yrs, function(y) mean(sm[hy==y]))
d <- data.frame(version = "v12", n_sets = nrow(b), pcor = round(median(b$pcor),2),
  kge_cal = round(kge12(sm[c0],o[c0]),2), nse_cal = round(nse(sm[c0],o[c0]),2), bias_cal = round(bi(sm[c0],o[c0])),
  kge_val = round(kge12(sm[v0],o[v0]),2), nse_val = round(nse(sm[v0],o[v0]),2), bias_val = round(bi(sm[v0],o[v0])),
  kge_anual = round(kge12(sa,oa),2), r_anual = round(cor(sa,oa),2), bias_anual = round(bi(sa,oa)),
  sca_kge = round(median(b$sca_kge),2), mb = round(median(b$mb_2010_2019),2))
write.csv(d, "metricas_v13b.csv", row.names = FALSE); print(t(d))
an <- read.csv(.p("anual_obs_vs_natural_dh_v13b.csv")); n <- read.csv(.p("natur_altomaipo.csv"))
j <- merge(an, n, by = "hy"); j <- j[j$hy >= 1992 & j$hy <= 2004, ]
cat(sprintf("\nAlto Maipo 1992-2004: KGE' %.2f | r %.2f | bias %+.0f %% | within band %d/%d\n",
  kge12(j$sim_med, j$q_nat), cor(j$sim_med, j$q_nat), bi(j$sim_med, j$q_nat),
  sum(j$q_nat >= j$sim_p05 & j$q_nat <= j$sim_p95), nrow(j)))
