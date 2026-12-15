# Figure translation: one source, two languages. Each figure is generated in Spanish and
# English from the SAME code and data, so the two versions cannot drift apart.
#   IDIOMA=en Rscript figs_paper_v13b.R  ->  figuras/en/
#   IDIOMA=es Rscript figs_paper_v13b.R  ->  figuras/es/
# tr() translates a single string; tr_plot() walks a ggplot object and translates titles,
# axis names, legends and facets.
IDIOMA <- tolower(Sys.getenv("IDIOMA", "es"))
DIR_FIG <- file.path("figuras", IDIOMA)
dir.create(DIR_FIG, recursive = TRUE, showWarnings = FALSE)

DIC <- c(
  "DGA 1982–1990 (n = 7 años)" = "DGA 1982–1990 (n = 7 years)",
  "Alto Maipo 1992–2004" = "Alto Maipo 1992–2004",
  "Q simulado, régimen natural" = "Simulated Q, natural regime",
  "DGA 1982–1991 (natural)" = "DGA 1982–1991 (natural)",
  "DGA 1992–2020 (intervenido)" = "DGA 1992–2020 (diverted)",
  "DGA, natural (1982–1990)" = "DGA, natural (1982–1990)",
  "Simulado natural 1992–2020" = "Simulated natural 1992–2020",
  "Alto Maipo, naturalizado (1992–2004)" = "Alto Maipo, naturalised (1992–2004)",
  "Simulado\n(633 sets)" = "Simulated\n(633 sets)",
  "media 1982–2014" = "mean 1982–2014",
  "forzante\nobservado" = "observed\nforcing",
  "nieve" = "snow", "hielo" = "ice", "lluvia" = "rain",
  "(a) Caudal mensual en régimen natural, antes de Alfalfal (1982–1991)" =
    "(a) Monthly streamflow under natural regime, before Alfalfal (1982–1991)",
  "(b) Ciclo anual del caudal (1982–1991)" = "(b) Annual streamflow cycle (1982–1991)",
  "(c) Cobertura nival (1999–2019)" = "(c) Snow cover (1999–2019)",
  "(d) Balance de masa\n2010–2019" = "(d) Mass balance\n2010–2019",
  "111 km² de huella en 1955 (Ayala et al. 2020)" =
    "111 km² footprint in 1955 (Ayala et al. 2020)",
  "74,5 km² en la capa del modelo, 2019 (DGA, 2022)" =
    "74.5 km² in the model layer, 2019 (DGA, 2022)",
  "(a) Aportes anuales (años hidrológicos abril–marzo)" =
    "(a) Annual contributions (water years April–March)",
  "(b) Ciclo anual medio" = "(b) Mean annual cycle",
  "(a) Caudal mensual simulado en régimen natural y observado (1982–2026)" =
    "(a) Simulated natural and observed monthly streamflow (1982–2026)",
  "(b) Ciclo anual y captación" = "(b) Annual cycle and diversion",
  "(c) Caudal medio anual" = "(c) Mean annual streamflow",
  "Geodésico\n(Hugonnet\net al., 2021)" = "Geodetic\n(Hugonnet\net al., 2021)",
  "Simulado\n(633 sets)" = "Simulated\n(633 sets)",
  "Q observado (DGA)" = "Observed Q (DGA)",
  "Calibración" = "Calibration",
  "Validación" = "Validation",
  "Geodésico" = "Geodetic",
  "(Hugonnet" = "(Hugonnet",
  "et al., 2021)" = "et al., 2021)",
  "Q simulado" = "Simulated Q",
  "Observado ± 1 DE" = "Observed ± 1 SD",
  "Simulado ± 1 DE" = "Simulated ± 1 SD",
  "Simulado" = "Simulated",
  "MODIS Terra (MOD10A1)" = "MODIS Terra (MOD10A1)",
  "Balance de masa (m w.e. a⁻¹)" = "Mass balance (m w.e. yr⁻¹)",
  "Caudal (m³ s⁻¹)" = "Streamflow (m³ s⁻¹)",
  "Área cubierta por nieve (%)" = "Snow-covered area (%)",
  "Aporte (mm a⁻¹)" = "Contribution (mm yr⁻¹)",
  "Captación estimada" = "Estimated diversion",
  "Naturalizado (Alto Maipo)" = "Naturalised (Alto Maipo)",
  "Diario, n = " = "Daily, n = ",
  # axes and units
  "Caudal natural (m³ s⁻¹)" = "Natural streamflow (m³ s⁻¹)",
  "Cobertura nival (%)" = "Snow cover (%)",
  "Elevación (m)" = "Elevation (m)",
  "Área de hielo (km²)" = "Ice area (km²)",
  "Volumen de hielo (km³)" = "Ice volume (km³)",
  "Espesor de hielo (m)" = "Ice thickness (m)",
  "Aporte de hielo puro (%)" = "Clean-ice contribution (%)",
  "Derretimiento de hielo (mm a⁻¹)" = "Ice melt (mm yr⁻¹)",
  "Lámina anual (mm)" = "Annual depth (mm)",
  "Precipitación (mm a⁻¹)" = "Precipitation (mm yr⁻¹)",
  "Mes" = "Month", "Año" = "Year", "Año hidrológico" = "Water year",
  # panel titles
  "(a) Cobertura nival diaria" = "(a) Daily snow cover",
  "(b) Ciclo anual" = "(b) Annual cycle",
  "(c) Sesgo zonal por estación" = "(c) Elevation bias by season",
  "(d) Robustez a las decisiones de procesamiento" = "(d) Robustness to processing choices",
  "(a) Área glaciar: reconstrucción 1955–2026 y proyección Δh 2026–2099" =
    "(a) Glacier area: 1955–2026 reconstruction and Δh projection 2026–2099",
  "(b) Volumen de hielo reconstruido" = "(b) Reconstructed ice volume",
  "(c) Espesor por banda (Millan et al. 2022)" = "(c) Thickness by band (Millan et al. 2022)",
  "(d) Aporte de hielo, área variable" = "(d) Ice contribution, time-varying area",
  "(a) Caudal natural reconstruido y proyectado" =
    "(a) Reconstructed and projected natural streamflow",
  "(b) Hielo: ya decreciente en 2026" = "(b) Ice melt: already declining by 2026",
  "(b) Pico de agua en la proyección" = "(b) Peak water within the projection",
  "(c) Composición del caudal: inicio y fin de siglo" =
    "(c) Streamflow composition: early and late century",
  # subtitles
  "La proyección parte de la climatología 1981–2014, no de la megasequía" =
    "Projections start from the 1981–2014 climatology, not from the megadrought",
  "falta nieve bajo 3.000 m en invierno" = "too little snow below 3,000 m in winter",
  "ninguna variante mueve KGE' más de 0,043" = "no variant shifts KGE' by more than 0.043",
  # legends
  "Modelo" = "Model", "Observado" = "Observed", "Hielo" = "Ice", "Nieve" = "Snow",
  "Lluvia" = "Rain", "Nieve sobre el glaciar" = "Snow on glacier",
  "Resto de la cuenca" = "Rest of the basin",
  "Invierno (JJA)" = "Winter (JJA)", "Verano (DEF)" = "Summer (DJF)",
  "referencia" = "reference", "nubes" = "clouds", "sin reinicio 5.000 m" = "no reset above 5,000 m",
  "Calibración" = "Calibration", "Validación" = "Validation",
  "Megasequía" = "Megadrought", "Captación" = "Diversion",
  "Caudal natural simulado" = "Simulated natural streamflow",
  "Caudal observado" = "Observed streamflow"
)

tr <- function(x) {
  if (IDIOMA == "es" || is.null(x) || !is.character(x)) return(x)
  vapply(x, function(s) {
    if (!is.na(DIC[s])) return(unname(DIC[s]))
    # composite text: translate each line separately
    pr <- strsplit(s, "\n", fixed = TRUE)[[1]]
    if (length(pr) > 1) {
      return(paste(vapply(pr, function(q) if (!is.na(DIC[q])) unname(DIC[q]) else q,
                          character(1), USE.NAMES = FALSE), collapse = "\n"))
    }
    s
  }, character(1), USE.NAMES = FALSE)
}

# translate the labels of a ggplot object (title, subtitle, axes, legends, facets)
tr_plot <- function(p) {
  if (IDIOMA == "es") return(p)
  if (inherits(p, "patchwork") || inherits(p, "gg")) {
    if (!is.null(p$labels)) p$labels <- lapply(p$labels, tr)
    if (!is.null(p$scales) && !is.null(p$scales$scales))
      for (i in seq_along(p$scales$scales)) {
        s <- p$scales$scales[[i]]
        if (!is.null(s$name) && is.character(s$name)) s$name <- tr(s$name)
        # do NOT assign s$labels with a function: it breaks the legend.
        if (!is.null(s$labels) && is.character(s$labels)) s$labels <- tr(s$labels)
        p$scales$scales[[i]] <- s
      }
    if (!is.null(p$facet$params$labeller) || !is.null(p$facet$params$facets))
      p$facet$params$labeller <- ggplot2::labeller(.default = function(v) tr(as.character(v)))
  }
  p
}

# save to figuras/<language>/ and, if asked, also as vector PDF
guardar <- function(p, nombre, ancho, alto, pdf = TRUE) {
  ggplot2::ggsave(file.path(DIR_FIG, paste0(nombre, ".png")), p,
                  width = ancho, height = alto, dpi = 300)
  if (pdf) ggplot2::ggsave(file.path(DIR_FIG, paste0(nombre, ".pdf")), p,
                           width = ancho, height = alto, device = grDevices::cairo_pdf)
  cat(sprintf("  %s/%s.png%s\n", DIR_FIG, nombre, if (pdf) " + .pdf" else ""))
}

MESES <- if (IDIOMA == "es") c("E","F","M","A","M","J","J","A","S","O","N","D") else
                             c("J","F","M","A","M","J","J","A","S","O","N","D")

# Some figures are composed by hand with grid viewports and do not go through ggsave,
# so guardar() does not serve them. guardar_grid() runs the same drawing code on both
# devices, so the PNG and the PDF cannot diverge.
guardar_grid <- function(nombre, ancho_px, alto_px, dibujar, res = 300) {
  grDevices::png(file.path(DIR_FIG, paste0(nombre, ".png")),
                 width = ancho_px, height = alto_px, res = res)
  dibujar(); invisible(grDevices::dev.off())
  grDevices::cairo_pdf(file.path(DIR_FIG, paste0(nombre, ".pdf")),
                       width = ancho_px / res, height = alto_px / res)
  dibujar(); invisible(grDevices::dev.off())
  cat(sprintf("  %s/%s.png + .pdf\n", DIR_FIG, nombre))
}

# Axis labels built with expression() do not pass through tr(), which works on strings.
# eje() returns the expression already built in the active language, so that there is a
# single definition per axis.
EJES <- list(
  caudal      = list(es = quote(Caudal~(m^3~s^-1)),
                     en = quote(Streamflow~(m^3~s^-1))),
  caudal_nat  = list(es = quote(Caudal~natural~(m^3~s^-1)),
                     en = quote(Natural~streamflow~(m^3~s^-1))),
  simulado    = list(es = quote(Simulado~(m^3~s^-1)),
                     en = quote(Simulated~(m^3~s^-1))),
  observado   = list(es = quote(Observado~o~naturalizado~(m^3~s^-1)),
                     en = quote(Observed~or~naturalised~(m^3~s^-1))),
  aporte_a    = list(es = quote(Aporte~(mm~a^-1)),
                     en = quote(Contribution~(mm~yr^-1))),
  aporte_mes  = list(es = quote(Aporte~(mm~mes^-1)),
                     en = quote(Contribution~(mm~month^-1))),
  fusion      = list(es = quote(Derretimiento~de~hielo~(mm~a^-1)),
                     en = quote(Ice~melt~(mm~yr^-1)))
)
eje <- function(clave) {
  e <- EJES[[clave]]
  if (is.null(e)) stop("undefined axis: ", clave)
  as.expression(e[[IDIOMA]])
}
