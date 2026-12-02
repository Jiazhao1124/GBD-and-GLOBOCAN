# Lancet/GBD house-style figures (R): Fig 2 (binned map with insets), Fig 4 (forest + dumbbell), Fig S1
suppressPackageStartupMessages({
  library(ggplot2); library(sf); library(dplyr); library(readr); library(patchwork); library(scales); library(ragg)
})
sf_use_s2(FALSE)
R  <- "data/results/"
FG <- "figures/"
dir.create(FG, showWarnings = FALSE)
FONT <- if ("Arial" %in% systemfonts::system_fonts()$family) "Arial" else "TeX Gyre Heros"  # IJC: Helvetica or Arial; TeX Gyre Heros = Helvetica clone
NAVY <- "#00468B"; RED <- "#ED0000"; INK <- "#000000"; GREY <- "#4D4D4D"
mm <- function(x) x / 25.4

theme_lancet <- function(base = 7) {
  theme_classic(base_size = base, base_family = FONT) +
    theme(axis.line = element_line(linewidth = 0.3, colour = INK),
          axis.ticks = element_line(linewidth = 0.3, colour = INK),
          axis.ticks.length = unit(1.2, "mm"),
          axis.text = element_text(colour = INK, size = base),
          axis.title = element_text(colour = INK, size = base),
          legend.text = element_text(size = base - 0.5),
          legend.title = element_text(size = base - 0.5),
          legend.key.size = unit(3, "mm"),
          legend.background = element_blank(),
          plot.tag = element_text(face = "bold", size = base + 2, family = FONT),
          plot.tag.position = c(0, 1),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold", size = base, hjust = 0),
          plot.margin = margin(8, 6, 3, 3))
}
save_fig <- function(p, name, w_mm, h_mm) {
  ggsave(paste0(FG, name, ".pdf"), p, width = mm(w_mm), height = mm(h_mm), device = cairo_pdf)
  ggsave(paste0(FG, name, ".png"), p, width = mm(w_mm), height = mm(h_mm), dpi = 600, device = agg_png, bg = "white")
  ggsave(paste0(FG, name, ".tiff"), p, width = mm(w_mm), height = mm(h_mm), dpi = 600, device = agg_tiff, bg = "white", compression = "lzw")
}

X <- read_csv(paste0(R, "model_frame.csv"), show_col_types = FALSE)

# ======================= Figure 2: GBD-style binned map with insets =======================
w <- st_read("geo/ne50.geojson", quiet = TRUE) |>
  mutate(iso3 = ifelse(ISO_A3 == "-99", ADM0_A3, ISO_A3),
         iso3 = recode(iso3, SOL = "SOM", KOS = "SRB", CYN = "CYP")) |>
  filter(ADM0_A3 != "ATA") |>
  st_make_valid()
cuts <- c(0, 0.67, 0.8, 0.9, 1.1, 1.25, 1.5, 2, Inf)
labs_bin <- c("<0.67", "0.67 to <0.80", "0.80 to <0.90", "0.90 to <1.10", "1.10 to <1.25", "1.25 to <1.50", "1.50 to <2.00", "≥2.00")
pal <- c("#2166AC", "#67A9CF", "#D1E5F0", "#F7F7F7", "#FDDBC7", "#F4A582", "#D6604D", "#B2182B")
names(pal) <- labs_bin
pal <- c(pal, "No data" = "#BFBFBF")
m <- w |> left_join(X |> select(iso3, ratio_anch), by = "iso3") |>
  mutate(bin = cut(ratio_anch, cuts, labels = labs_bin, right = FALSE),
         bin = factor(ifelse(is.na(bin), "No data", as.character(bin)), levels = c(labs_bin, "No data")))
NA_COL <- "#BFBFBF"
base_map <- function(d) {
  ggplot(d) + geom_sf(aes(fill = bin), colour = "#7F7F7F", linewidth = 0.05) +
    scale_fill_manual(values = pal, drop = FALSE)
}
pmain <- base_map(m) +
  coord_sf(crs = "+proj=robin", expand = FALSE, datum = NA) +
  guides(fill = guide_legend(title = "GBD / GLOBOCAN,\nall-cancer deaths, 2024", ncol = 1, byrow = TRUE,
                             override.aes = list(colour = "#7F7F7F", linewidth = 0.2))) +
  theme_void(base_family = FONT, base_size = 7) +
  theme(legend.position = c(0.06, 0.29), legend.justification = c(0, 0.5),
        legend.title = element_text(size = 6.5, face = "bold"), legend.text = element_text(size = 6),
        legend.key.size = unit(2.6, "mm"),
        plot.margin = margin(0, 0, 0, 0))

boxes <- list(
  "Caribbean and central America" = c(-92, -59, 7, 29.3),
  "Persian Gulf"                  = c(45, 57, 22, 29.7),
  "Balkan Peninsula"              = c(13, 30, 39, 48.5),
  "Southeast Asia"                = c(92, 128, -10, 15.5),
  "West Africa"                   = c(-18, -6, 5.5, 14),
  "Eastern Mediterranean"         = c(30, 38, 29.5, 34.5),
  "Northern Europe"               = c(3, 29, 50, 60.4))
insets <- lapply(names(boxes), function(nm) {
  b <- boxes[[nm]]
  base_map(m) + coord_sf(xlim = b[1:2], ylim = b[3:4], expand = FALSE, datum = NA) +
    labs(title = nm) + theme_void(base_family = FONT) +
    theme(legend.position = "none", plot.title = element_text(size = 5.5, hjust = 0.5, margin = margin(0, 0, 1, 0)),
          panel.border = element_rect(colour = INK, fill = NA, linewidth = 0.25), plot.margin = margin(1, 1.5, 1, 1.5))
})
prow <- wrap_plots(insets, nrow = 1)
p2 <- pmain / prow + plot_layout(heights = c(3.9, 1))
save_fig(p2, "Figure2_map", 170, 104)

# ======================= Figure 4A: forest plot with estimate column =======================
rg <- read_csv(paste0(R, "regression_results.csv"), show_col_types = FALSE) |>
  filter(term != "Population (per 10-fold)")
outs <- c("GBD (anchored 2024) vs GLOBOCAN", "GBD 2021 forecast vs GLOBOCAN",
          "Cancer revision, GBD 2023 vs 2021", "CVD revision, GBD 2023 vs 2021")
out_lab <- c("Discordance: GBD 2023 (2024) vs GLOBOCAN", "Discordance: GBD 2021 forecast vs GLOBOCAN",
             "Revision: cancer, GBD 2023 vs GBD 2021", "Revision: CVD, GBD 2023 vs GBD 2021")
rows <- list(); y <- 0
for (i in seq_along(outs)) {
  y <- y + 1; rows[[length(rows) + 1]] <- tibble(y = y, label = out_lab[i], kind = "head", coef = NA, lo = NA, hi = NA, p = NA, term = NA)
  for (t in c("Vital registration (yes vs no)", "SDI (per 0.1)")) {
    r <- rg |> filter(outcome == outs[i], term == t)
    y <- y + 1
    rows[[length(rows) + 1]] <- tibble(y = y, label = ifelse(t == "SDI (per 0.1)", "SDI, per 0.1", "Vital registration, yes vs no"),
                                       kind = "row", coef = r$coef, lo = r$lo, hi = r$hi, p = r$p, term = t)
  }
  y <- y + 0.4
}
fd <- bind_rows(rows) |> mutate(y = max(y) + 1 - y)
fmtp <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
fd <- fd |> mutate(est = ifelse(kind == "row", sprintf("%.3f (%.3f to %.3f)", coef, lo, hi), ""),
                   est = gsub("-", "−", est), pl = fmtp(p))
ytop <- max(fd$y) + 1
lab_panel <- ggplot(fd) +
  geom_text(aes(x = ifelse(kind == "head", 0, 0.06), y = y, label = label, fontface = ifelse(kind == "head", "bold", "plain")),
            hjust = 0, size = 2.35, family = FONT) +
  annotate("text", x = 0, y = ytop, label = "Outcome and covariate", hjust = 0, fontface = "bold", size = 2.35, family = FONT) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0.5, ytop + 0.3), expand = c(0, 0)) +
  theme_void()
plot_panel <- ggplot(fd |> filter(kind == "row")) +
  geom_vline(xintercept = 0, linewidth = 0.3, linetype = "22", colour = GREY) +
  geom_errorbarh(aes(y = y, xmin = lo, xmax = hi, colour = term), height = 0, linewidth = 0.45) +
  geom_point(aes(y = y, x = coef, colour = term, shape = term), size = 1.5, fill = "white", stroke = 0.6) +
  scale_colour_manual(values = c("Vital registration (yes vs no)" = NAVY, "SDI (per 0.1)" = RED), guide = "none") +
  scale_shape_manual(values = c("Vital registration (yes vs no)" = 15, "SDI (per 0.1)" = 21), guide = "none") +
  scale_y_continuous(limits = c(0.5, ytop + 0.3), expand = c(0, 0)) +
  scale_x_continuous(limits = c(-0.21, 0.02), breaks = seq(-0.2, 0, 0.05), labels = function(x) gsub("-", "−", format(x))) +
  labs(x = "Difference in absolute log ratio (95% CI)\n\u2190 Smaller instability or discordance") +
  theme_lancet() + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_blank(), axis.title.y = element_blank())
est_panel <- ggplot(fd) +
  geom_text(aes(x = 0, y = y, label = est), hjust = 0, size = 2.35, family = FONT) +
  geom_text(aes(x = 0.74, y = y, label = pl), hjust = 0, size = 2.35, family = FONT) +
  annotate("text", x = 0, y = ytop, label = "Coefficient (95% CI)", hjust = 0, fontface = "bold", size = 2.35, family = FONT) +
  annotate("text", x = 0.74, y = ytop, label = "p value", hjust = 0, fontface = "bold", size = 2.35, family = FONT) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0.5, ytop + 0.3), expand = c(0, 0)) +
  theme_void()
p4a <- (lab_panel | plot_panel | est_panel) + plot_layout(widths = c(1.35, 1.1, 1)) &
  theme(plot.margin = margin(14, 3, 3, 3))  # room above the table header for the "(A)" tag

# ======================= Figure 4B: dumbbell =======================
Z <- X |> mutate(r_gbd = neo_anch / cvd_anch, r_glo = glo_all / cvd_anch) |>
  filter((r_gbd >= 1) != (r_glo >= 1)) |>
  mutate(name = recode(location_name, "Bolivia (Plurinational State of)" = "Bolivia", "Brunei Darussalam" = "Brunei"),
         name = reorder(name, r_gbd))
zl <- bind_rows(Z |> transmute(name, ratio = r_gbd, source = "GBD"),
                Z |> transmute(name, ratio = r_glo, source = "GLOBOCAN"))
p4b <- ggplot() +
  geom_vline(xintercept = 1, linewidth = 0.3, colour = INK) +
  geom_segment(data = Z, aes(x = r_glo, xend = r_gbd, y = name, yend = name), colour = "#A6A6A6", linewidth = 0.5) +
  geom_point(data = zl, aes(x = ratio, y = name, colour = source, shape = source), size = 1.6, fill = "white", stroke = 0.6) +
  scale_colour_manual(values = c(GBD = NAVY, GLOBOCAN = RED), name = "Source of cancer deaths") +
  scale_shape_manual(values = c(GBD = 15, GLOBOCAN = 21), name = "Source of cancer deaths") +
  scale_x_log10(breaks = c(0.4, 0.6, 0.8, 1, 1.25), labels = c("0.4", "0.6", "0.8", "1.0", "1.25"), limits = c(0.4, 1.35)) +
  labs(x = "Ratio of cancer to CVD deaths, 2024 (log scale)", y = NULL) +
  theme_lancet() +
  theme(legend.position = "top", legend.justification = c(0, 1), legend.direction = "horizontal", legend.title = element_text(face = "bold"), legend.margin = margin(0, 0, 0, 0), plot.margin = margin(8, 6, 3, 3))
p4 <- wrap_elements(full = p4a) / p4b + plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "A", tag_prefix = "(", tag_suffix = ")") & theme(plot.tag = element_text(face = "bold", size = 9, family = FONT))
save_fig(p4, "Figure4_forest_reversals", 170, 150)

# ======================= Supplementary Figure S1 =======================
rv <- read_csv(paste0(R, "revision_long.csv.gz"), show_col_types = FALSE) |>
  filter(year <= 2021) |>
  group_by(cause, metric, year) |>
  summarise(outside = 100 * mean(outside_ui21), .groups = "drop") |>
  mutate(cause = factor(recode(cause, neo = "Cancer", cvd = "Cardiovascular diseases"), levels = c("Cancer", "Cardiovascular diseases")),
         metric = factor(recode(metric, ASR = "Age-standardised death rate", Deaths = "Death counts"),
                         levels = c("Age-standardised death rate", "Death counts")))
mk <- function(d) ggplot(d, aes(year, outside, colour = cause, linetype = cause)) +
  geom_line(linewidth = 0.5) +
  scale_colour_manual(values = c(Cancer = NAVY, "Cardiovascular diseases" = RED), name = NULL) +
  scale_linetype_manual(values = c(Cancer = "solid", "Cardiovascular diseases" = "42"), name = NULL) +
  scale_y_continuous(limits = c(0, 60), breaks = seq(0, 60, 10), expand = c(0, 0)) +
  scale_x_continuous(breaks = seq(1990, 2020, 5)) +
  labs(x = "Year", y = "GBD 2023 estimates outside\nGBD 2021 95% UI (%)", subtitle = unique(d$metric)) +
  theme_lancet() + theme(plot.subtitle = element_text(size = 7, margin = margin(0, 0, 2, 0)))
ps1 <- (mk(filter(rv, metric == "Age-standardised death rate")) + theme(legend.position = c(0.98, 0.15), legend.justification = c(1, 0))) +
  (mk(filter(rv, metric == "Death counts")) + theme(legend.position = "none", axis.title.y = element_blank())) +
  plot_annotation(tag_levels = "A", tag_prefix = "(", tag_suffix = ")") & theme(plot.tag = element_text(face = "bold", size = 9, family = FONT))
save_fig(ps1, "FigureS1_ui_coverage", 170, 70)
cat("done\n")
