# Fig. 3: simulated snow-covered area against MODIS MOD10A1, in the style of Fig. 2.
# KGE' is the modified Kling-Gupta efficiency (Kling et al., 2012), with the ratio of
# coefficients of variation, not the original KGE of Gupta et al. (2009).
suppressMessages({library(ggplot2); library(dplyr); library(tidyr); library(patchwork)})
.a <- commandArgs(trailingOnly = FALSE); .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
if (length(.f)) setwd(dirname(normalizePath(.f)))   # run from anywhere
.p <- function(f) if (file.exists(f)) f else file.path("..", "results", f)
SOLO_FUNCIONES_V13B <- TRUE; source("calib_v13b.R")
source("fig_idioma.R")

ink <- "#222222"; blue <- "#2a78d6"; orange <- "#eb6834"
thp <- theme_bw(base_size = 10) + theme(panel.grid = element_blank(),
  plot.title = element_text(face = "bold", size = 10),
  plot.subtitle = element_text(size = 8.5, colour = "#555555"),
  legend.background = element_blank(), legend.key = element_blank(),
  legend.title = element_blank(), axis.text = element_text(colour = ink))

beh <- read.csv("conjunto_comportamiento_v13b.csv")
NS <- as.integer(Sys.getenv("NSET", "150"))  # fixed, so the two language versions are identical
if (nrow(beh) > NS) beh <- beh[round(seq(1, nrow(beh), length.out = NS)), ]

S <- sapply(seq_len(nrow(beh)), function(i) sca_sim(unlist(beh[i, rownames(rng)]))$basin)
B <- lapply(seq_len(nrow(beh)), function(i) sca_sim(unlist(beh[i, rownames(rng)]))$bands)

kge12 <- function(s, o) { r <- cor(s, o); b <- mean(s)/mean(o)
  g <- (sd(s)/mean(s))/(sd(o)/mean(o)); 1 - sqrt((r-1)^2 + (b-1)^2 + (g-1)^2) }

d <- data.frame(date = mm$date, med = apply(S, 1, median),
                lo = apply(S, 1, quantile, .05), hi = apply(S, 1, quantile, .95))
o <- data.frame(date = obs$date, sca = obs$sca_40)
sm <- apply(S, 1, median)[ko]
e <- sm - obs$sca_40
nse <- 1 - sum(e^2) / sum((obs$sca_40 - mean(obs$sca_40))^2)
txt <- sprintf("KGE' = %.2f\nNSE = %.2f\nr = %.2f\nRMSE = %.0f %%\nBIAS = %+.0f %%",
               kge12(sm, obs$sca_40), nse, cor(sm, obs$sca_40),
               100*sqrt(mean(e^2)), 100*mean(e))

# (a) daily series
p1 <- ggplot() +
  geom_ribbon(data = d, aes(date, ymin = 100*lo, ymax = 100*hi), fill = blue, alpha = .25) +
  geom_line(data = d, aes(date, 100*med), colour = blue, linewidth = .3) +
  geom_point(data = o, aes(date, 100*sca), colour = ink, size = .25, alpha = .5) +
  annotate("label", x = min(d$date), y = 3, hjust = 0, vjust = 0, label = txt,
           size = 2.5, label.size = 0, fill = "white", alpha = .8, lineheight = .95) +
  scale_x_date(NULL, date_breaks = "3 years", date_labels = "%Y") +
  scale_y_continuous("Cobertura nival (%)", limits = c(0, 100), expand = c(0, 0)) +
  labs(title = "(a) Cobertura nival diaria",
       subtitle = sprintf(if (IDIOMA == "es") "puntos: MODIS MOD10A1 (n = %d días con <10 %% de píxeles inválidos); línea y banda: mediana y 5-95 %% del conjunto" else "dots: MODIS MOD10A1 (n = %d days with <10 %% invalid pixels); line and band: median and 5-95 %% of the ensemble", nrow(obs))) +
  thp

# (b) annual cycle
ca <- data.frame(mes = as.integer(format(obs$date, "%m")), obs = obs$sca_40, sim = sm,
                 lo = apply(S, 1, quantile, .05)[ko], hi = apply(S, 1, quantile, .95)[ko]) %>%
  group_by(mes) %>% summarise(obs = mean(obs), sim = mean(sim),
                              lo = mean(lo), hi = mean(hi), .groups = "drop")
p2 <- ggplot(ca, aes(mes)) +
  geom_ribbon(aes(ymin = 100*lo, ymax = 100*hi), fill = blue, alpha = .2) +
  geom_line(aes(y = 100*sim, colour = "Modelo"), linewidth = .7) +
  geom_point(aes(y = 100*obs, colour = "MODIS"), size = 1.6) +
  scale_colour_manual(values = c(Modelo = blue, MODIS = ink),
                      labels = c(Modelo = tr("Modelo"), MODIS = "MODIS")) +
  scale_x_continuous(NULL, breaks = 1:12, labels = MESES) +
  scale_y_continuous("Cobertura nival (%)", limits = c(0, 100), expand = c(0, 0)) +
  labs(title = "(b) Ciclo anual") +
  thp + theme(legend.position = c(.98, .98), legend.justification = c(1, 1))

# (c) bias by elevation band, winter against summer
bm <- Reduce(`+`, B) / length(B)
est <- ifelse(as.integer(format(obs$date, "%m")) %in% c(6, 7, 8), "Invierno (JJA)",
       ifelse(as.integer(format(obs$date, "%m")) %in% c(12, 1, 2), "Verano (DEF)", NA))
zb <- do.call(rbind, lapply(c("Invierno (JJA)", "Verano (DEF)"), function(s) {
  k <- which(!is.na(est) & est == s)
  data.frame(estacion = s, z = basin$mean_elev,
             sim = colMeans(bm[ko[k], , drop = FALSE]),
             obs = sapply(seq_len(nrow(basin)), function(j) {
               cc <- sprintf("b%d_sca", basin$elev_band[j])
               if (cc %in% names(obs)) mean(obs[[cc]][k]) else NA }))
}))
zb <- zb[!is.na(zb$obs), ]
p3 <- ggplot(zb) +
  geom_path(aes(100*obs, z, colour = "MODIS"), linewidth = .6) +
  geom_path(aes(100*sim, z, colour = "Modelo"), linewidth = .6) +
  facet_wrap(~estacion) +
  scale_colour_manual(values = c(Modelo = blue, MODIS = ink),
                      labels = c(Modelo = tr("Modelo"), MODIS = "MODIS")) +
  scale_x_continuous("Cobertura nival (%)", limits = c(0, 100), expand = c(0, 0),
                     breaks = c(0, 50, 100)) +
  scale_y_continuous(tr("Elevación (m)"), limits = c(1700, 5900)) +
  labs(title = "(c) Sesgo zonal por estación",
       subtitle = "falta nieve bajo 3.000 m en invierno") +
  thp + theme(legend.position = c(.07, .97), legend.justification = c(0, 1),
              strip.background = element_blank())

# (d) sensitivity to the processing choices
sv <- read.csv("sensibilidad_sca_v13b.csv")
sv$etq <- (if (IDIOMA == "es") c("referencia", "NDSI 0,1", "SWE 5 mm", "SWE 20 mm", "SWE 30 mm",
   "nubes 5 %", "nubes 20 %", "nubes 30 %", "sin reinicio 5.000 m") else
  c("reference", "NDSI 0.1", "SWE 5 mm", "SWE 20 mm", "SWE 30 mm",
    "clouds 5 %", "clouds 20 %", "clouds 30 %", "no reset above 5,000 m"))[seq_len(nrow(sv))]
sv$etq <- factor(sv$etq, levels = rev(sv$etq))
p4 <- ggplot(sv, aes(KGE, etq)) +
  geom_vline(xintercept = sv$KGE[1], linetype = "dotted", colour = ink) +
  geom_point(aes(colour = etq == sv$etq[1]), size = 2) +
  scale_colour_manual(values = c(`TRUE` = orange, `FALSE` = blue), guide = "none") +
  scale_x_continuous("KGE'", limits = c(.74, .87)) + ylab(NULL) +
  labs(title = "(d) Robustez a las decisiones de procesamiento",
       subtitle = "ninguna variante mueve KGE' más de 0,043") +
  thp

FIG <- (tr_plot(p1) / (tr_plot(p2) | tr_plot(p3)) / tr_plot(p4)) +
  plot_layout(heights = c(1, 1, .75))
guardar(FIG, "Fig3_cobertura_nival", 10, 9.5)
cat(txt, "\n")
