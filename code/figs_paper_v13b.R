# Paper figures: (Fig. 2) calibration and validation, (Fig. 4) components, (Fig. 5) Alfalfal.
# KGE' is the modified Kling-Gupta efficiency (Kling et al., 2012).
suppressMessages({library(ggplot2); library(dplyr)})
.a <- commandArgs(trailingOnly = FALSE); .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
if (length(.f)) setwd(dirname(normalizePath(.f)))   # run from anywhere
.p <- function(f) if (file.exists(f)) f else file.path("..", "results", f)
source("fig_idioma.R")   # IDIOMA=es|en -> figuras/<idioma>/
# The figure must show the run with VARIABLE glacier area, which is the one the
# manuscript reports; the fixed-area run is only a contrast.
r <- readRDS("reconstruccion_dh_v13b.rds"); cp <- readRDS("componentes_v13b.rds"); beh <- read.csv("conjunto_comportamiento_v13b.csv")
b <- cp$best; K <- 543 * 1e3 / 86400   # mm/d -> m3/s
# reconstruccion_dh_v13b.rds does not store the observed series (only date, sims and
# glac): it is taken from the streamflow record and aligned by date.
if (is.null(r$obs)) {
  .qo <- read.csv(file.path("..",
                            "model_setup/qout_05706001_dia.csv"))
  .qo$date <- as.Date(.qo$date)
  # Q comes in mm/day, like the simulations; the script converts it with K
  r$obs <- .qo$Q[match(r$date, .qo$date)]
}
# The MEDIAN of the behavioural ensemble is plotted, not the best set: that is what
# Table 1 reports, and it keeps figure and text from giving different metrics
# (the best set gave KGE' 0.88 in calibration against 0.80 for the median).
d <- data.frame(date = r$date, obs = r$obs * K, best = apply(r$sims, 1, median, na.rm = TRUE) * K, lo = apply(r$sims, 1, quantile, .05, na.rm = TRUE) * K,
                hi = apply(r$sims, 1, quantile, .95, na.rm = TRUE) * K)
d$ym <- as.Date(format(d$date, "%Y-%m-01"))
mo <- d %>% group_by(ym) %>% summarise(n = sum(!is.na(obs)), obs = if (n >= 25) mean(obs, na.rm = TRUE) else NA,
                                      best = mean(best), lo = mean(lo), hi = mean(hi), .groups = "drop")
kge12 <- function(s,o){r<-cor(s,o);b<-mean(s)/mean(o);g<-(sd(s)/mean(s))/(sd(o)/mean(o));1-sqrt((r-1)^2+(b-1)^2+(g-1)^2)}
met <- function(s, o) { k <- !is.na(o) & !is.na(s); s <- s[k]; o <- o[k]
  sprintf("KGE' = %.2f\nNSE = %.2f\nRMSE = %.1f m³/s\nBIAS = %+.0f %%", kge12(s, o), 1 - sum((s - o)^2) / sum((o - mean(o))^2), sqrt(mean((s - o)^2)), 100 * (mean(s) - mean(o)) / mean(o)) }
cal <- mo$ym >= as.Date("1982-04-01") & mo$ym < as.Date("1986-04-01"); val <- mo$ym >= as.Date("1986-04-01") & mo$ym < as.Date("1991-04-01")
nat <- mo[mo$ym >= as.Date("1982-04-01") & mo$ym < as.Date("1991-04-01"), ]
ink <- "#222222"; blue <- "#2a78d6"; orange <- "#eb6834"
thp <- theme_bw(base_size = 10) + theme(panel.grid = element_blank(), plot.title = element_text(face = "bold", size = 10),
  legend.background = element_blank(), legend.key = element_blank(), legend.title = element_blank(), axis.text = element_text(colour = ink))

# (a) monthly streamflow under natural regime
pa <- ggplot(nat, aes(ym)) +
  annotate("rect", xmin = as.Date("1982-04-01"), xmax = as.Date("1986-03-31"), ymin = -Inf, ymax = Inf, fill = "#fbe3cf") +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = blue, alpha = .25) +
  geom_line(aes(y = obs, colour = "Q observado (DGA)"), linewidth = .5) + geom_line(aes(y = best, colour = "Q simulado"), linewidth = .5) +
  annotate("text", x = as.Date("1982-05-01"), y = 45, label = paste0("Calibración\n", met(nat$best[cal[mo$ym %in% nat$ym]], nat$obs[cal[mo$ym %in% nat$ym]])), hjust = 0, vjust = 1, size = 2.7) +
  annotate("text", x = as.Date("1986-06-01"), y = 45, label = paste0("Validación\n", met(nat$best[val[mo$ym %in% nat$ym]], nat$obs[val[mo$ym %in% nat$ym]])), hjust = 0, vjust = 1, size = 2.7) +
  scale_colour_manual(values = c("Q observado (DGA)" = ink, "Q simulado" = blue), labels = c("Q observado (DGA)" = tr("Q observado (DGA)"), "Q simulado" = tr("Q simulado"))) +
  scale_y_continuous(eje("caudal"), limits = c(0, 46), expand = c(0, 0)) + scale_x_date(NULL, date_breaks = "2 years", date_labels = "%Y") +
  labs(title = tr("(a) Caudal mensual en régimen natural, antes de Alfalfal (1982–1991)")) + thp + theme(legend.position = c(.99, .99), legend.justification = c(1, 1))
# (b) seasonal cycle of streamflow 1982-1991 with interannual standard deviation
cyc <- nat %>% filter(ym >= as.Date("1982-04-01")) %>% mutate(m = as.integer(format(ym, "%m"))) %>% group_by(m) %>%
  summarise(o = mean(obs, na.rm = TRUE), osd = sd(obs, na.rm = TRUE), s = mean(best), ssd = sd(best), .groups = "drop")
mlab <- c("E","F","M","A","M","J","J","A","S","O","N","D")
pb <- ggplot(cyc, aes(m)) + geom_ribbon(aes(ymin = pmax(o - osd, 0), ymax = o + osd, fill = "Observado ± 1 DE"), alpha = .25) +
  geom_ribbon(aes(ymin = pmax(s - ssd, 0), ymax = s + ssd, fill = "Simulado ± 1 DE"), alpha = .25) +
  geom_line(aes(y = o), colour = ink, linetype = "dashed") + geom_line(aes(y = s), colour = blue, linetype = "dashed") +
  scale_fill_manual(values = c("Observado ± 1 DE" = "#7a7a7a", "Simulado ± 1 DE" = blue), labels = c("Observado ± 1 DE" = tr("Observado ± 1 DE"), "Simulado ± 1 DE" = tr("Simulado ± 1 DE"))) +
  scale_x_continuous(NULL, breaks = 1:12, labels = mlab) + scale_y_continuous(eje("caudal"), expand = c(0, 0), limits = c(0, NA)) +
  labs(title = tr("(b) Ciclo anual del caudal (1982–1991)")) + thp + theme(legend.position = c(.02, .98), legend.justification = c(0, 1))
# (c) annual cycle of snow cover against MODIS (1999-2019)
sc <- read.csv("sca_mensual_v13b.csv")
pc <- ggplot(sc, aes(mes)) + geom_ribbon(aes(ymin = 100 * lo, ymax = 100 * hi), fill = blue, alpha = .25) +
  geom_line(aes(y = 100 * best, colour = "Simulado"), linetype = "dashed") + geom_line(aes(y = 100 * obs, colour = "MODIS Terra (MOD10A1)")) +
  annotate("text", x = 1.2, y = 98, label = paste(readLines(.p("sca_metricas_v13b.txt")), collapse = "\n"), hjust = 0, vjust = 1, size = 2.7) +
  scale_colour_manual(values = c("Simulado" = blue, "MODIS Terra (MOD10A1)" = ink), labels = c("Simulado" = tr("Simulado"), "MODIS Terra (MOD10A1)" = tr("MODIS Terra (MOD10A1)"))) +
  scale_x_continuous(NULL, breaks = 1:12, labels = mlab) + scale_y_continuous(tr("Área cubierta por nieve (%)"), limits = c(0, 100), expand = c(0, 0)) +
  labs(title = tr("(c) Cobertura nival (1999–2019)")) + thp + theme(legend.position = c(.99, .02), legend.justification = c(1, 0))
# (d) glacier mass balance 2010-2019
mbd <- data.frame(x = sprintf("Simulado\n(%d sets)", nrow(beh)), mb = beh$mb_2010_2019)
pd <- ggplot() + geom_boxplot(data = mbd, aes(x, mb), fill = blue, alpha = .25, colour = blue, width = .45, outlier.size = .8) +
  geom_pointrange(aes(x = "Geodésico\n(Hugonnet\net al., 2021)", y = -0.65, ymin = -0.85, ymax = -0.45), colour = ink) +
  geom_hline(yintercept = 0, colour = "#999999", linewidth = .3) +
  scale_y_continuous(tr("Balance de masa (m w.e. a⁻¹)"), limits = c(-1, 0.05)) + scale_x_discrete(NULL) +
  labs(title = tr("(d) Balance de masa\n2010–2019")) + thp
guardar_grid("Fig2_calibracion_validacion", 2800, 2200, function() {
  grid::grid.newpage(); lay <- grid::grid.layout(2, 3, heights = c(1, 1), widths = c(1.1, 1.1, .8))
  grid::pushViewport(grid::viewport(layout = lay))
  print(pa, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1:3)); print(pb, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
  print(pc, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 2)); print(pd, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 3))
})

# Fig. 4: components (best set), annual and annual cycle, mm/a over the basin
c3 <- as.data.frame(cp$comp[, , b]); c3$date <- cp$date; c3$hy <- as.integer(format(c3$date, "%Y")) - (as.integer(format(c3$date, "%m")) < 4)
ann <- c3 %>% filter(hy >= 1982, hy <= 2018) %>% group_by(hy) %>% summarise(across(c(ice, snow, rain), sum), .groups = "drop")
tot <- colSums(ann[, c("ice", "snow", "rain")]); pc3 <- round(100 * tot / sum(tot))
lab <- c(ice = sprintf("Derretimiento de hielo = %d %%", pc3["ice"]), snow = sprintf("Derretimiento de nieve = %d %%", pc3["snow"]), rain = sprintf("Lluvia = %d %%", pc3["rain"]))
cols <- setNames(c("#1f6f78", "#c9c9c9", "#7b6fd6"), lab)
la <- tidyr::pivot_longer(ann, c(ice, snow, rain)); la$name <- factor(lab[la$name], levels = lab[c("rain", "snow", "ice")])
p4a <- ggplot(la, aes(hy, value, fill = name)) + annotate("rect", xmin = 2009.5, xmax = 2018.5, ymin = 0, ymax = Inf, fill = "#f3efe6") +
  geom_area(colour = NA) + annotate("text", x = 2010, y = Inf, label = tr("Megasequía"), vjust = 1.5, hjust = 0, size = 2.8, colour = "#555555") +
  scale_fill_manual(values = cols, breaks = lab) + scale_x_continuous(NULL, breaks = seq(1982, 2018, 4), expand = c(0, 0)) +
  scale_y_continuous(eje("aporte_a"), expand = c(0, 0)) + labs(title = tr("(a) Aportes anuales (años hidrológicos abril–marzo)")) + thp +
  theme(legend.position = "none")
mm_ <- c3 %>% filter(hy >= 1982, hy <= 2018) %>% mutate(m = as.integer(format(date, "%m")), y = format(date, "%Y")) %>%
  group_by(y, m) %>% summarise(across(c(ice, snow, rain), sum), .groups = "drop") %>% group_by(m) %>% summarise(across(c(ice, snow, rain), mean))
lm_ <- tidyr::pivot_longer(mm_, c(ice, snow, rain)); lm_$name <- factor(lab[lm_$name], levels = lab[c("rain", "snow", "ice")])
p4b <- ggplot(lm_, aes(m, value, fill = name)) + geom_area(colour = NA) + scale_fill_manual(values = cols, breaks = lab) +
  scale_x_continuous(NULL, breaks = 1:12, labels = mlab, expand = c(0, 0)) + scale_y_continuous(eje("aporte_mes"), expand = c(0, 0)) +
  labs(title = tr("(b) Ciclo anual medio")) + thp + theme(legend.position = c(.5, .98), legend.justification = c(.5, 1))
png(file.path(DIR_FIG, "Fig4_hielo_componentes.png"), width = 2800, height = 1150, res = 300)
grid::grid.newpage(); grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2, widths = c(1.8, 1))))
print(p4a, vp = grid::viewport(layout.pos.col = 1)); print(p4b, vp = grid::viewport(layout.pos.col = 2)); invisible(dev.off())
cat("best-set percentages:", pc3, "\n")

# ---------- Fig. 5, same style as Fig. 2 ----------
a <- read.csv(.p("anual_obs_vs_natural_dh_v13b.csv")); a$obs[a$ok == 0] <- NA
n <- read.csv(.p("natur_altomaipo.csv"))
mo2 <- mo %>% filter(ym >= as.Date("1982-04-01"), ym < as.Date("2026-04-01"))
f5a <- ggplot(mo2, aes(ym)) +
  annotate("rect", xmin = as.Date("1991-04-01"), xmax = as.Date("2026-04-01"), ymin = -Inf, ymax = Inf, fill = "#fbe3cf") +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = blue, alpha = .25) +
  geom_line(aes(y = obs, colour = "Q observado (DGA)"), linewidth = .4) + geom_line(aes(y = best, colour = "Q simulado, régimen natural"), linewidth = .4) +
  annotate("text", x = as.Date("1982-06-01"), y = 45, label = "Régimen natural", hjust = 0, vjust = 1, size = 2.9, fontface = "italic") +
  annotate("text", x = as.Date("1991-09-01"), y = 45, label = "Alfalfal en operación: la DGA mide el caudal remanente (el registro de la DGA termina en jun-2020)", hjust = 0, vjust = 1, size = 2.9, fontface = "italic") +
  scale_colour_manual(values = c("Q observado (DGA)" = ink, "Q simulado, régimen natural" = blue), labels = c("Q observado (DGA)" = tr("Q observado (DGA)"), "Q simulado, régimen natural" = tr("Q simulado, régimen natural"))) +
  scale_y_continuous(eje("caudal"), limits = c(0, 46), expand = c(0, 0)) + scale_x_date(NULL, date_breaks = "5 years", date_labels = "%Y", expand = c(0, 0)) +
  labs(title = tr("(a) Caudal mensual simulado en régimen natural y observado (1982–2026)")) + thp + theme(legend.position = c(.99, .80), legend.justification = c(1, 1))
cy2 <- mo2 %>% filter(ym < as.Date("2020-04-01")) %>% mutate(m = as.integer(format(ym, "%m")), per = ifelse(ym < as.Date("1991-04-01"), "pre", "post")) %>%
  group_by(per, m) %>% summarise(o = mean(obs, na.rm = TRUE), s = mean(best), .groups = "drop")
w <- tidyr::pivot_wider(cy2, names_from = per, values_from = c(o, s))
f5b <- ggplot(w, aes(m)) +
  geom_ribbon(aes(ymin = s_post, ymax = o_post, fill = "Captación estimada"), alpha = .6) +
  geom_line(aes(y = o_pre, colour = "DGA 1982–1991 (natural)"), linewidth = .6) +
  geom_line(aes(y = o_post, colour = "DGA 1992–2020 (intervenido)"), linewidth = .6) +
  geom_line(aes(y = s_post, colour = "Simulado natural 1992–2020"), linewidth = .6, linetype = "dashed") +
  scale_colour_manual(values = c("DGA 1982–1991 (natural)" = ink, "DGA 1992–2020 (intervenido)" = orange, "Simulado natural 1992–2020" = blue), labels = c("DGA 1982–1991 (natural)" = tr("DGA 1982–1991 (natural)"), "DGA 1992–2020 (intervenido)" = tr("DGA 1992–2020 (intervenido)"), "Simulado natural 1992–2020" = tr("Simulado natural 1992–2020"))) +
  scale_fill_manual(values = c("Captación estimada" = "#bdbdbd"), labels = c("Captación estimada" = tr("Captación estimada"))) +
  scale_x_continuous(NULL, breaks = 1:12, labels = mlab) + scale_y_continuous(eje("caudal"), expand = c(0, 0), limits = c(0, 32)) +
  labs(title = tr("(b) Ciclo anual y captación")) + thp + theme(legend.position = c(.5, .98), legend.justification = c(.5, 1))
v0 <- a %>% filter(hy >= 1982, hy <= 1990, !is.na(obs)); v1 <- v0 %>% filter(hy != 1988); v2 <- inner_join(a, n, by = "hy") %>% filter(hy >= 1992, hy <= 2004)
m2 <- function(s, o) sprintf("KGE' = %.2f | NSE = %.2f | r = %.2f\nRMSE = %.1f m³/s | BIAS = %+.0f %%", kge12(s, o), 1 - sum((s - o)^2) / sum((o - mean(o))^2), cor(s, o), sqrt(mean((s - o)^2)), 100 * (mean(s) - mean(o)) / mean(o))
f5c <- ggplot() + geom_abline(colour = "#999999", linewidth = .3) +
  geom_errorbar(data = v2, aes(x = q_nat, ymin = sim_p05, ymax = sim_p95), colour = orange, width = 0, alpha = .6) +
  geom_point(data = v1, aes(obs, sim_med, colour = "DGA, natural (1982–1990)"), size = 1.8) +
  geom_point(data = v2, aes(q_nat, sim_med, colour = "Alto Maipo, naturalizado (1992–2004)"), shape = 17, size = 1.9) +
  annotate("text", x = .4, y = 16.8, hjust = 0, vjust = 1, size = 2.3, colour = ink, label = paste0(tr("DGA 1982–1990 (n = 7 años)"), ":\n", m2(v1$sim_med, v1$obs))) +
  annotate("text", x = .4, y = 14.6, hjust = 0, vjust = 1, size = 2.3, colour = orange, label = paste0(tr("Alto Maipo 1992–2004"), ":\n", m2(v2$sim_med, v2$q_nat))) +
  scale_colour_manual(values = c("DGA, natural (1982–1990)" = ink, "Alto Maipo, naturalizado (1992–2004)" = orange), labels = c("DGA, natural (1982–1990)" = tr("DGA, natural (1982–1990)"), "Alto Maipo, naturalizado (1992–2004)" = tr("Alto Maipo, naturalizado (1992–2004)"))) +
  scale_x_continuous(eje("observado"), limits = c(0, 17), expand = c(0, 0)) +
  scale_y_continuous(eje("simulado"), limits = c(0, 17), expand = c(0, 0)) +
  labs(title = tr("(c) Caudal medio anual")) + thp + theme(legend.position = c(.99, .02), legend.justification = c(1, 0))
guardar_grid("Fig3_caudal_natural", 2800, 2200, function() {
  grid::grid.newpage(); grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 2, widths = c(1, 1))))
  print(f5a, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1:2)); print(f5b, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
  print(f5c, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 2))
})
cat(m2(v1$sim_med, v1$obs), "\n", m2(v2$sim_med, v2$q_nat), "\n")
