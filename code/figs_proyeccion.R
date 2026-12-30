# Ice and projection figures, in the style of Fig. 2.
#   Fig. 7: glacier area and volume 1955-2100 (Delta-h module)
#   Fig. 8: projected streamflow, components and peak water
suppressMessages({library(ggplot2); library(dplyr); library(tidyr); library(patchwork)})
# The current run is v13b, the VARIABLE-AREA one. v13 is fixed-area and serves only as
# a contrast. The junction between reconstruction and projection is checked below.
.a <- commandArgs(trailingOnly = FALSE); .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
if (length(.f)) setwd(dirname(normalizePath(.f)))   # run from anywhere
.p <- function(f) if (file.exists(f)) f else file.path("..", "results", f)
VER <- Sys.getenv("CALIB", "v13b")
source("fig_idioma.R")
dir.create("figura nueva", showWarnings = FALSE)

ink <- "#222222"; blue <- "#2a78d6"; orange <- "#eb6834"; green <- "#3f9b5c"
COL <- c("SSP1-2.6" = blue, "SSP2-4.5" = orange, "SSP5-8.5" = "#b3202c")
thp <- theme_bw(base_size = 10) + theme(panel.grid = element_blank(),
  plot.title = element_text(face = "bold", size = 10),
  plot.subtitle = element_text(size = 8.5, colour = "#555555"), legend.background = element_blank(),
  legend.key = element_blank(), legend.title = element_blank(),
  axis.text = element_text(colour = ink))
etiq <- function(x) c(ssp1_2_6 = "SSP1-2.6", ssp2_4_5 = "SSP2-4.5", ssp5_8_5 = "SSP5-8.5")[x]

hist <- read.csv(.p("area_glaciar_1955_2026.csv"))
pj <- read.csv(sprintf("proyeccion_%s.csv", VER))
pj$esc <- etiq(pj$escenario)
K <- 543 * 1e3 / 86400 / 365.25          # mm/a -> m3/s

# Junction check: the projection starts in the same year the reconstruction ends and
# must start from its value. Otherwise two different runs are being mixed and the
# figure would show a jump that the data do not have.
.ultimo <- hist$area_km2[which.max(hist$anio)]
.primero <- median(pj$area_hielo_km2[pj$hy == min(pj$hy)])
if (abs(.primero - .ultimo) > 0.05)
  stop(sprintf(paste("the projection (%s) does not join the reconstruction:",
                     "%.2f km2 contra %.2f km2. Revisa CALIB."),
               VER, .primero, .ultimo))
cat(sprintf("empalme verificado: %.2f km2 en %d\n", .ultimo, max(hist$anio)))

# ----------------------------------------------------------------- Fig. 7
res_a <- pj %>% group_by(esc, hy) %>%
  summarise(med = median(area_hielo_km2), lo = min(area_hielo_km2),
            hi = max(area_hielo_km2), .groups = "drop")
p7a <- ggplot() +
  annotate("rect", xmin = 1955, xmax = 2026, ymin = -Inf, ymax = Inf, fill = "#f0f0f0") +
  geom_line(data = hist, aes(anio, area_km2), colour = ink, linewidth = .6) +
  geom_ribbon(data = res_a, aes(hy, ymin = lo, ymax = hi, fill = esc), alpha = .2) +
  geom_line(data = res_a, aes(hy, med, colour = esc), linewidth = .6) +
  # The two anchors. The 1955 one is the glacier FOOTPRINT (111 km2); the line starts at
  # 105.8 km2 because 5.2 km2 of that footprint do not exceed the minimum viable
  # thickness. The 2019 one is the inventoried area, at the real survey date
  # (area-weighted mean 2019.5), not the publication date.
  annotate("point", x = 1955, y = 111, colour = orange, size = 2) +
  annotate("text", x = 1958, y = 111, label = tr("111 km² de huella en 1955 (Ayala et al. 2020)"),
           hjust = 0, size = 2.6, colour = orange) +
  annotate("point", x = 2019, y = 74.5, colour = orange, size = 2) +
  annotate("text", x = 2026, y = 86, label = tr("74,5 km² en la capa del modelo, 2019 (DGA, 2022)"),
           hjust = 0, size = 2.6, colour = orange) +
  scale_colour_manual(values = COL) + scale_fill_manual(values = COL) +
  scale_x_continuous(NULL, breaks = seq(1960, 2100, 20)) +
  scale_y_continuous(tr("Área de hielo (km²)"), limits = c(0, 120), expand = c(0, 0)) +
  labs(title = "(a) Área glaciar: reconstrucción 1955–2026 y proyección Δh 2026–2099") +
  thp + theme(legend.position = c(.99, .99), legend.justification = c(1, 1))

p7b <- ggplot(hist, aes(anio, vol_km3)) +
  geom_line(colour = ink, linewidth = .6) +
  scale_x_continuous(NULL, breaks = seq(1960, 2020, 10)) +
  scale_y_continuous(tr("Volumen de hielo (km³)"), limits = c(0, NA), expand = c(0, 0)) +
  labs(title = "(b) Volumen de hielo reconstruido") + thp

# thickness profile by elevation band
esp <- read.csv(.p("espesor_bandas.csv"))
p7c <- ggplot(esp, aes(espesor_m, mean_elev)) +
  geom_path(colour = blue, linewidth = .6) + geom_point(colour = blue, size = 1) +
  scale_x_continuous("Espesor de hielo (m)", limits = c(0, NA), expand = c(0, 0)) +
  scale_y_continuous(tr("Elevación (m)")) +
  labs(title = "(c) Espesor por banda (Millan et al. 2022)") + thp

# historical ice contribution with variable area
ah <- read.csv(sprintf("aporte_hielo_dh_%s.csv", VER))
p7d <- ggplot(ah, aes(hy)) +
  geom_ribbon(aes(ymin = 100 * hielo_p05, ymax = 100 * hielo_p95), fill = blue, alpha = .25) +
  geom_line(aes(y = 100 * hielo), colour = blue, linewidth = .6) +
  annotate("rect", xmin = 2010, xmax = 2019, ymin = -Inf, ymax = Inf,
           fill = "#fbe3cf", alpha = .5) +
  scale_x_continuous(NULL) +
  scale_y_continuous("Aporte de hielo puro (%)", limits = c(0, NA), expand = c(0, 0)) +
  labs(title = "(d) Aporte de hielo, área variable") + thp

guardar((tr_plot(p7a) / (tr_plot(p7b) | tr_plot(p7c) | tr_plot(p7d))) +
          plot_layout(heights = c(1.1, 1)), "Fig4_hielo", 10, 7.2)

# ----------------------------------------------------------------- Fig. 8
qa <- pj %>% group_by(esc, hy) %>%
  summarise(med = median(q_mm) * K, lo = quantile(q_mm, .1) * K,
            hi = quantile(q_mm, .9) * K, .groups = "drop")
hq <- read.csv(sprintf("anual_obs_vs_natural_dh_%s.csv", VER))
p8a <- ggplot() +
  geom_line(data = hq, aes(hy, sim_med), colour = ink, linewidth = .5) +
  geom_ribbon(data = qa, aes(hy, ymin = lo, ymax = hi, fill = esc), alpha = .2) +
  geom_line(data = qa, aes(hy, med, colour = esc), linewidth = .6) +
  geom_hline(yintercept = mean(hq$sim_med[hq$hy >= 1982 & hq$hy <= 2014]),
             linetype = "dotted", colour = ink) +
  annotate("text", x = 1983, y = mean(hq$sim_med[hq$hy >= 1982 & hq$hy <= 2014]),
           label = tr("media 1982–2014"), hjust = 0, vjust = -0.5, size = 2.5, colour = ink) +
  scale_colour_manual(values = COL) + scale_fill_manual(values = COL) +
  scale_x_continuous(NULL, breaks = seq(1980, 2100, 20)) +
  scale_y_continuous(eje("caudal_nat"), limits = c(0, NA), expand = c(0, 0)) +
  labs(title = "(a) Caudal natural reconstruido y proyectado",
       subtitle = "La proyección parte de la climatología 1981–2014, no de la megasequía") +
  thp + theme(legend.position = c(.99, .99), legend.justification = c(1, 1))

# peak water. Two cautions:
#  (1) the 21-year moving average has no valid value until 10 years after the start, so
#      its first valid point is NOT a peak; the maximum is required not to fall against
#      the edge of the window.
#  (2) the historical run and the projection use different forcing and are NOT comparable
#      in absolute value: the projection starts from the 1981-2014 climatology and does
#      not continue the megadrought. The peak is therefore sought ONLY within the
#      projection and declared conditional on that climatology.
hist_mm <- merge(ah[, c("hy", "hielo")], hq[, c("hy", "sim_med")], by = "hy")
hist_mm$h <- hist_mm$hielo * hist_mm$sim_med / K
pw <- pj %>% group_by(esc, hy) %>% summarise(h = median(hielo_mm), .groups = "drop") %>%
  group_by(esc) %>% arrange(hy) %>%
  mutate(s = stats::filter(h, rep(1 / 21, 21), sides = 2)) %>% ungroup()
val <- pw %>% filter(!is.na(s))
borde <- c(min(val$hy), max(val$hy))
picos <- val %>% group_by(esc) %>% slice_max(s, n = 1) %>% ungroup() %>%
  mutate(en_borde = hy <= borde[1] + 1 | hy >= borde[2] - 1)
p8b <- ggplot(pw, aes(hy, h, colour = esc)) +
  geom_line(data = hist_mm, aes(hy, h), colour = "#888888", linewidth = .35, inherit.aes = FALSE) +
  annotate("rect", xmin = -Inf, xmax = 2026, ymin = -Inf, ymax = Inf, fill = "#000000", alpha = .04) +
  geom_line(alpha = .3, linewidth = .3) + geom_line(aes(y = s), linewidth = .7) +
  geom_vline(data = picos[!picos$en_borde, ], aes(xintercept = hy, colour = esc),
             linetype = "dashed") +
  geom_text(data = picos[!picos$en_borde, ], aes(hy, s, label = hy),
            hjust = -0.15, vjust = -0.6, size = 2.6) +
  annotate("text", x = 1985, y = Inf, label = tr("forzante\nobservado"),
           hjust = 0, vjust = 1.3, size = 2.4, colour = "#888888") +
  scale_colour_manual(values = COL) +
  scale_x_continuous(NULL, limits = c(1982, 2100)) +
  scale_y_continuous(eje("fusion"), limits = c(0, NA), expand = c(0, 0)) +
  labs(title = if (all(picos$en_borde)) "(b) Hielo: ya decreciente en 2026"
       else "(b) Pico de agua en la proyección") +
  thp + theme(legend.position = "none")
cat("\npeaks (en_borde = the maximum falls against the window edge, so it is not a peak):\n")
print(as.data.frame(picos[, c("esc", "hy", "en_borde")]))

# annual cycle: present against end of century (annual fraction as a monthly proxy)
cmp <- pj %>% mutate(per = ifelse(hy <= 2045, "2026–2045", ifelse(hy >= 2080, "2080–2099", NA))) %>%
  filter(!is.na(per)) %>% group_by(esc, per) %>%
  summarise(hielo = mean(hielo_mm), nieve = mean(nieve_mm),
            otro = mean(q_mm - hielo_mm - nieve_mm), .groups = "drop") %>%
  pivot_longer(c(hielo, nieve, otro))
p8c <- ggplot(cmp, aes(per, value, fill = name)) +
  geom_col(width = .65) + facet_wrap(~esc) +
  scale_fill_manual(values = c(hielo = blue, nieve = "#9ec9f0", otro = "#cccccc"),
                    labels = c(hielo = "Hielo", nieve = "Nieve sobre el glaciar",
                               otro = "Resto de la cuenca")) +
  scale_y_continuous(tr("Lámina anual (mm)"), expand = c(0, 0)) + xlab(NULL) +
  labs(title = "(c) Composición del caudal: inicio y fin de siglo") + guides(fill = guide_legend(nrow = 1)) +
  thp + theme(legend.position = "top", strip.background = element_blank())

guardar((tr_plot(p8a) / (tr_plot(p8b) | tr_plot(p8c))) + plot_layout(heights = c(1, 1)),
        "Fig5_proyecciones", 10, 7.2)

cat("Fig. 7 and Fig. 8 saved\n")
print(as.data.frame(picos[, c("esc", "hy")]))
