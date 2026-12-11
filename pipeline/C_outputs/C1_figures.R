# Figures 1-5.

source("pipeline/R/00_config.R"); source("pipeline/R/00_functions.R")
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(scales) })

# ---- Style ------------------------------------------------------------------------------
# Elsevier artwork guidelines (Health & Place): use Arial/Helvetica, Times, Courier or Symbol;
# Arial is used here. Graphs at >= 1000 dpi -> 1200 dpi. Liberation Sans (metric-identical
# to Arial) is the fallback where Arial is not installed.
FONT <- if (nrow(systemfonts::match_fonts("Arial")) && grepl("Arial", systemfonts::match_fonts("Arial")$path)) "Arial" else "Liberation Sans"
update_geom_defaults("text", list(family = FONT)); update_geom_defaults("label", list(family = FONT))
DPI_OUT <- 1200
PANEL <- "#EFEFEF"; FRAME <- "#C9C9C9"; INK <- "#1A1A1A"; SUB <- "#4A4A4A"; REF <- "#8A8A8A"
# Lancet journal palette (ggsci "lancet"): #00468B #ED0000 #42B540 #0099B4 #925E9F #FDAF91 #AD002A #ADB6B6
GRP  <- c(White = "#00468B", Black = "#ED0000", Hispanic = "#42B540", Mixed = "#ADB6B6", Asian = "#925E9F")
HOLC <- c(A = "#42B540", B = "#0099B4", C = "#FDAF91", D = "#AD002A")   # HOLC map order (green, blue, yellow-ish, red) in Lancet colours
ACC_AIR <- "#0099B4"; ACC_NAT <- "#925E9F"; LGREY <- "#6F7878"
LBL <- 6.5 / .pt                                       # value labels: 6.5 pt
th <- theme_minimal(base_size = 7.5, base_family = FONT) + theme(
  panel.background = element_rect(fill = "white", colour = NA),
  panel.border = element_rect(fill = NA, colour = FRAME, linewidth = 0.4),
  panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#ECECEC", linewidth = 0.35),
  axis.ticks = element_line(colour = FRAME, linewidth = 0.35), axis.ticks.length = unit(2, "pt"),
  axis.text = element_text(colour = SUB, size = 6.5), axis.title = element_text(colour = SUB, size = 7),
  axis.title.x = element_text(margin = margin(t = 5)), axis.title.y = element_text(margin = margin(r = 6)),
  plot.title = element_text(size = 8.5, face = "bold", colour = INK, margin = margin(b = 7)),
  plot.title.position = "plot", plot.margin = margin(8, 12, 8, 8),
  legend.position = "top", legend.justification = "left", legend.title = element_blank(),
  legend.text = element_text(size = 6.5, colour = SUB), legend.key.size = unit(3, "mm"),
  legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -4, -4),
  strip.text = element_text(size = 7, face = "bold", colour = SUB, hjust = 0), panel.spacing = unit(5, "pt"))
theme_set(th)
no_xgrid <- theme(panel.grid.major.x = element_blank())
no_ygrid <- theme(panel.grid.major.y = element_blank())
ttl <- function(letter, text) paste0(letter, "   ", text)
lighten <- function(hex, a = 0.55) { v <- grDevices::col2rgb(hex)
  out <- grDevices::rgb(t(v + (255 - v) * a), maxColorValue = 255); names(out) <- names(hex); out }
grp_f <- function(x, lv = names(GRP)) factor(x, levels = lv)
rt <- function(f) fread(file.path(OUT_TAB, paste0(f, ".csv")))
f2s <- function(x, d = 2) formatC(x, format = "f", digits = d)
ci_lab <- function(e, l, h, d = 2) paste0(f2s(e, d), " (", f2s(l, d), "–", f2s(h, d), ")")
MM <- function(x) x / 25.4
# old figure files (earlier names/versions) are removed so only the current set remains
old <- list.files(OUT_FIG, pattern = "\\.(png|tif|tiff|pdf)$", full.names = TRUE)
if (length(old)) { unlink(old); msg("removed", length(old), "old figure files") }
save_fig <- function(p, name, h, w = MM(190)) {
  ggsave(file.path(OUT_FIG, paste0(name, ".png")), p, width = w, height = h, units = "in",
         dpi = DPI_OUT, device = ragg::agg_png, bg = "white")                       # for viewing
  ggsave(file.path(OUT_FIG, paste0(name, ".tif")), p, width = w, height = h, units = "in",
         dpi = DPI_OUT, device = ragg::agg_tiff, compression = "lzw", bg = "white")  # for submission
  msg(sprintf("figure: %-34s %3.0f x %3.0f mm @ %d dpi (png + tif), font %s", name, w * 25.4, h * 25.4, DPI_OUT, FONT))
}

m <- read_master()[analytic == TRUE]
g3 <- c("White", "Black", "Hispanic")
GRP_SOFT <- lighten(GRP, 0.3); HOLC_SOFT <- lighten(HOLC, 0.3)   # softer tints for filled areas in Fig 1

# =============================================================================
# Fig 1. Exposure distributions and joint hotspot prevalence
# =============================================================================
dens <- function(var, xlab, title) {
  d <- m[dominant_group %in% g3 & is.finite(get(var))]
  d[, wt := total_pop / sum(total_pop), by = dominant_group]
  # group names as coloured text in the top-left corner (no legend box)
  pk <- data.table(g = factor(g3, g3), x = -2.85, y = c(1.15, 1.05, 0.95))
  ggplot(d, aes(x = .data[[var]], weight = wt, colour = grp_f(dominant_group, g3), fill = grp_f(dominant_group, g3))) +
    geom_vline(xintercept = 0, colour = REF, linewidth = 0.3, linetype = 2) +
    geom_density(alpha = 0.05, linewidth = 0.55, adjust = 1.1) +
    geom_text(data = pk, aes(x, y, label = g, colour = g), inherit.aes = FALSE, hjust = 0,
              size = 7 / .pt, fontface = "bold") +
    scale_colour_manual(values = GRP_SOFT, guide = "none") + scale_fill_manual(values = GRP_SOFT, guide = "none") +
    coord_cartesian(xlim = c(-3, 3), ylim = c(0, 1.25)) + scale_x_continuous(breaks = -3:3) +      # same axes in a and b
    scale_y_continuous(breaks = seq(0, 1.2, 0.4), expand = expansion(c(0, 0))) +
    labs(x = xlab, y = "Density", title = title) + no_xgrid
}
p1a <- dens("lst_z", "Summer LST, within-metro z-score", ttl("a", "Land surface temperature"))
p1b <- dens("pm25_z", expression("Summer PM"[2.5] * ", within-metro z-score"), ttl("b", "Fine particulate matter"))

# c, d: observed share (coloured bar) in front of the share expected by chance (grey ghost bar)
t2 <- rt("table2_rates_by_group")[, g := grp_f(dominant_group)]
t2[, `:=`(joint = 100 * P_joint, indep = 100 * P_heat * P_pm)]
YJ <- scale_y_continuous(limits = c(0, 30), breaks = seq(0, 30, 10), expand = expansion(c(0, 0)))   # same y in c and d
p1c <- ggplot(t2, aes(g)) +
  geom_col(aes(y = indep), width = 0.78, fill = "#E6E6E6") +
  geom_col(aes(y = joint, fill = g), width = 0.5) +
  geom_text(aes(y = joint, label = paste0(f2s(joint, 1), "%")), vjust = -0.7, size = LBL, colour = INK, fontface = "bold") +
  annotate("text", x = 0.45, y = 29, hjust = 0, vjust = 1, size = LBL, colour = SUB,
           label = "Grey: expected if heat and PM2.5\nwere independent") +
  scale_fill_manual(values = GRP_SOFT, guide = "none") + YJ +
  labs(x = NULL, y = "Residents in joint hotspots (%)", title = ttl("c", "Joint hotspots by predominant group")) + no_xgrid

h5a <- rt("table5A_holc_descriptives")
or4 <- rt("table5B_holc_sequential")[model == "M4"]
h5a[, indep := heat_pct * pm_pct / 100]
p1d <- ggplot(h5a, aes(grade)) +
  geom_col(aes(y = indep), width = 0.78, fill = "#E6E6E6") +
  geom_col(aes(y = joint_pct, fill = grade), width = 0.5) +
  geom_text(aes(y = joint_pct, label = paste0(f2s(joint_pct, 1), "%")), vjust = -0.7, size = LBL, colour = INK, fontface = "bold") +
  annotate("text", x = 0.45, y = 29, hjust = 0, vjust = 1, size = LBL, colour = SUB,
           label = paste0("Adjusted OR, D vs A: ", ci_lab(or4$OR, or4$OR_lo, or4$OR_hi))) +
  scale_fill_manual(values = HOLC_SOFT, guide = "none") + YJ +
  scale_x_discrete(labels = c(A = "A (Best)", B = "B", C = "C", D = "D (Hazardous)")) +
  labs(x = NULL, y = "Residents in joint hotspots (%)", title = ttl("d", "Joint hotspots by 1930s HOLC grade")) + no_xgrid

m[, gf := grp_f(dominant_group)]
p1e <- ggplot(m, aes(gf, ccei, fill = gf, colour = gf)) +
  geom_hline(yintercept = 0, colour = REF, linewidth = 0.3, linetype = 2) +
  geom_violin(scale = "width", width = 0.7, alpha = 0.16, linewidth = 0.4) +
  geom_boxplot(width = 0.09, outlier.shape = NA, linewidth = 0.45, fill = "white") +
  scale_fill_manual(values = GRP_SOFT, guide = "none") + scale_colour_manual(values = GRP_SOFT, guide = "none") +
  coord_cartesian(ylim = c(-3, 3)) + scale_y_continuous(breaks = -3:3) +
  labs(x = NULL, y = "CCEI (within-metro SD units)", title = ttl("e", "Composite co-exposure index by predominant group")) + no_xgrid

# rows 1-2: four identical panels; row 3: one full-width panel with the same height
top1 <- (p1a | p1b) / (p1c | p1d) & theme(aspect.ratio = 0.68)
fig1 <- wrap_plots(top1, p1e + theme(aspect.ratio = 0.68 / 2.15), ncol = 1, heights = c(2, 1))
save_fig(fig1, "fig1_exposure_joint_hotspots", h = MM(225))

# =============================================================================
# Fig 2. Co-occurrence beyond chance
# =============================================================================
s5 <- rt("tableS5_cer")[, g := grp_f(group, g3)]
p2a <- ggplot(s5, aes(g, cer_strat, colour = g)) +
  geom_hline(yintercept = 1, colour = REF, linewidth = 0.35, linetype = 2) +
  geom_linerange(aes(ymin = cer_strat_lo, ymax = cer_strat_hi), linewidth = 0.8) +
  geom_point(size = 2.6) +
  geom_text(aes(label = f2s(cer_strat)), nudge_x = 0.07, hjust = 0, size = LBL, colour = INK) +
  scale_colour_manual(values = GRP, guide = "none") + scale_y_continuous(limits = c(0.6, 3.2), breaks = c(1, 1.5, 2, 2.5, 3)) +   # same CER axis as c
  scale_x_discrete(expand = expansion(add = 0.5)) +
  labs(x = NULL, y = "Conditional exceedance ratio", title = ttl("a", "CER by group")) + no_xgrid

dec <- rt("decomposition_black_white")
lv <- c("Heat ratio", "PM2.5 ratio", "Expected if\nindependent", "Dependence ratio\n(CER B/W)", "Observed\njoint ratio")
dd <- data.table(term = factor(lv, lv),
                 v = c(dec$heat_ratio, dec$pm_ratio, dec$independence_implied, dec$dependence_ratio, dec$joint_ratio),
                 kind = c("part", "part", "mid", "part", "result"))
p2b <- ggplot(dd, aes(term, v)) +
  geom_hline(yintercept = 1, colour = REF, linewidth = 0.35, linetype = 2) +
  geom_segment(aes(xend = term, y = 1, yend = v, colour = kind), linewidth = 0.8) +
  geom_point(aes(colour = kind), size = 2.6) +
  geom_text(aes(label = f2s(v), vjust = ifelse(v >= 1, -1, 0.5), hjust = ifelse(v >= 1, 0.5, -0.35)), size = LBL, colour = INK) +
    scale_colour_manual(values = c(part = LGREY, mid = lighten(GRP[["Black"]], 0.45), result = GRP[["Black"]]), guide = "none") +
  scale_y_log10(limits = c(0.42, 13), breaks = c(0.5, 1, 2, 4, 8)) +
  labs(x = NULL, y = "Black / White (log scale)", title = ttl("b", "Decomposition of the Black/White joint hotspot ratio")) + no_xgrid

p2c <- ggplot(h5a, aes(grade, cer_strat, colour = grade)) +
  geom_hline(yintercept = 1, colour = REF, linewidth = 0.35, linetype = 2) +
  geom_segment(aes(xend = grade, y = 1, yend = cer_strat), linewidth = 0.8) +
  geom_point(size = 2.6) +
  geom_text(aes(label = f2s(cer_strat), vjust = ifelse(cer_strat >= 1, -1, 2)), size = LBL, colour = INK) +
  scale_colour_manual(values = HOLC, guide = "none") + scale_y_continuous(limits = c(0.6, 3.2), breaks = c(1, 1.5, 2, 2.5, 3)) +   # same CER axis as a
  labs(x = NULL, y = "Conditional exceedance ratio", title = ttl("c", "CER by HOLC grade")) + no_xgrid

fig2 <- (p2a / p2b / p2c) &
  theme(aspect.ratio = 0.45, plot.margin = margin(6, 8, 8, 4))   # stacked, three identical full-width panel boxes
save_fig(fig2, "fig2_cooccurrence_beyond_chance", w = MM(140), h = MM(200))   # 1.5-column width

# =============================================================================
# Fig 3. Tail co-occurrence
# =============================================================================
s8 <- rt("tableS8_chi_curve")[, g := grp_f(group, g3)]
xu <- scale_x_continuous(breaks = c(0.70, 0.80, 0.90), limits = c(0.69, 0.98))
tail_row <- function(est, lo, hi, ref, ylab, title, ylim) {
  ggplot(s8, aes(u, .data[[est]], colour = g, fill = g)) +
    ref +
    geom_ribbon(aes(ymin = .data[[lo]], ymax = .data[[hi]]), alpha = 0.16, colour = NA) +
    geom_line(linewidth = 0.7) + geom_point(size = 1.3) +
    facet_wrap(~ g, nrow = 1) +
    scale_colour_manual(values = GRP, guide = "none") + scale_fill_manual(values = GRP, guide = "none") + xu +
    coord_cartesian(ylim = ylim) + scale_y_continuous(breaks = seq(-0.2, 0.8, 0.2), labels = function(x) formatC(x, format = "f", digits = 1)) +
    labs(x = "Within-metro quantile u", y = ylab, title = title) +
    theme(strip.text = element_text(size = 7, face = "bold", colour = INK, hjust = 0, margin = margin(b = 3)),
          aspect.ratio = 0.78, panel.spacing.x = unit(8, "pt"),   # identical panel boxes in both rows
          plot.margin = margin(6, 4, 6, 4))
}
p3a <- tail_row("chi", "chi_lo", "chi_hi",
                geom_line(aes(u, independence), colour = INK, linetype = "22", linewidth = 0.4, inherit.aes = FALSE),
                expression(chi(u)), ttl("a", "Conditional exceedance probability (dashed: independence, 1 \u2212 u)"), c(-0.3, 0.8))
p3b <- tail_row("chibar", "chibar_lo", "chibar_hi",
                geom_hline(yintercept = 0, colour = INK, linetype = "22", linewidth = 0.4),
                expression(bar(chi)(u)), ttl("b", "Dependence strength in the joint tail (dashed: independence, 0)"), c(-0.3, 0.8))
fig3 <- (p3a / p3b) & theme(axis.title.y = element_text(margin = margin(r = 4)))
save_fig(fig3, "fig3_tail_cooccurrence", h = MM(140))

# =============================================================================
# Fig 4. Geography
# =============================================================================
cs <- rt("cbsa_slopes_and_gaps")
cs[, city := sub("[-,/].*$", "", cbsa_title)]
ga <- cs[is.finite(bw_ccei_gap) & n_Black >= 10][order(bw_ccei_gap)][, city := factor(city, city)]
p4a <- ggplot(ga, aes(bw_ccei_gap, city)) +
  geom_vline(xintercept = 0, colour = REF, linewidth = 0.35) +
  geom_segment(aes(x = 0, xend = bw_ccei_gap, yend = city), colour = lighten(GRP[["Black"]], 0.5), linewidth = 0.55) +
  geom_point(colour = GRP[["Black"]], size = 1.5) +
  scale_x_continuous(expand = expansion(c(0, 0.05))) +
  labs(x = "Black − White mean CCEI (within-metro SD)", y = NULL, title = ttl("a", "Black–White CCEI gap by metro")) + no_ygrid
sl <- cs[order(slope)][, city := factor(city, city)]
p4b <- ggplot(sl, aes(slope, city)) +
  geom_vline(xintercept = 0, colour = REF, linewidth = 0.35) +
  geom_errorbar(aes(xmin = slope - 1.96 * slope_se, xmax = slope + 1.96 * slope_se), width = 0, orientation = "y",
                colour = lighten(GRP[["White"]], 0.45), linewidth = 0.55) +
  geom_point(colour = GRP[["White"]], size = 1.5) +
  scale_x_continuous(expand = expansion(c(0, 0.05))) +
  labs(x = "CCEI per SD of % people of colour (95% CI)", y = NULL, title = ttl("b", "Within-metro gradient by metro")) + no_ygrid

# metro-level Black/White joint hotspot ratio (population-weighted), same definition as B1
mm <- copy(m)
mm[, `:=`(h = as.integer(lst_z > quantile(lst_z, P_PRIMARY, type = 7)),
          p = as.integer(pm25_z > quantile(pm25_z, P_PRIMARY, type = 7))), by = cbsa_code]
mm[, j := h * p]
cr <- mm[dominant_group %in% c("White", "Black"), .(pj = sum(j * total_pop) / sum(total_pop), n = .N), by = .(cbsa_code, dominant_group)]
cr <- dcast(cr, cbsa_code ~ dominant_group, value.var = c("pj", "n"))
cen <- mm[, .(lon = weighted.mean(lon, total_pop), lat = weighted.mean(lat, total_pop), pop = sum(total_pop)), by = .(cbsa_code, cbsa_title)]
cr <- merge(cen, cr, by = "cbsa_code", all.x = TRUE)
cr[, ratio := fifelse(!is.na(n_Black) & n_Black >= 10 & pj_White > 0, pj_Black / pj_White, NA_real_)]
cr[, ratio_c := pmin(ratio, 12)]
fwrite(cr, file.path(OUT_TAB, "fig4_cbsa_bw_joint_ratio.csv"))
if (requireNamespace("maps", quietly = TRUE)) {
  suppressPackageStartupMessages(library(sf))
  ALB <- 5070
  st <- st_transform(st_as_sf(maps::map("state", fill = TRUE, plot = FALSE)), ALB)
  pts <- st_transform(st_as_sf(cr, coords = c("lon", "lat"), crs = 4326), ALB)
  pts <- pts[order(-pts$pop), ]
  p4c <- ggplot() +
    geom_sf(data = st, fill = "#F7F7F7", colour = "black", linewidth = 0.25) +   # black state boundaries
    geom_sf(data = pts[is.na(pts$ratio), ], aes(size = pop), shape = 21, fill = "white", colour = "#9A9A9A", stroke = 0.45) +
    geom_sf(data = pts[!is.na(pts$ratio), ], aes(size = pop, fill = ratio_c), shape = 21, colour = "black", stroke = 0.3) +
    scale_fill_gradientn(colours = c("#FDE6E6", "#FDAF91", GRP[["Black"]], "#AD002A"), limits = c(0, 12),
                         breaks = c(0, 3, 6, 9, 12), labels = c("0", "3", "6", "9", "12+"), name = "Black/White\njoint ratio") +
    scale_size_area(max_size = 8, breaks = c(2e6, 5e6, 1e7, 2e7), labels = c("2M", "5M", "10M", "20M"), name = "Population") +
    coord_sf(crs = ALB, datum = NA, expand = FALSE) +
    labs(title = ttl("c", "Black/White joint hotspot ratio by metro")) +
    theme_void(base_family = FONT, base_size = 7.5) +
    theme(plot.title = element_text(size = 8.5, face = "bold", colour = INK, margin = margin(b = 7)),
          legend.position = "right", legend.title = element_text(size = 6.5, colour = SUB),
          legend.text = element_text(size = 6.5, colour = SUB), legend.key.height = unit(4, "mm"),
          legend.key.width = unit(2.8, "mm"), plot.margin = margin(8, 12, 8, 8)) +
    guides(fill = guide_colourbar(order = 1), size = guide_legend(order = 2, override.aes = list(fill = "#BDBDBD", colour = "white")))
} else {
  p4c <- ggplot() + labs(title = ttl("c", "(install the 'maps' package to draw the map)")) + theme_void()
}
fig4 <- (p4a | p4b) / p4c + plot_layout(heights = c(1.65, 1))
save_fig(fig4, "fig4_geography", h = MM(245))

# =============================================================================
# Fig 5. Robustness
# =============================================================================
t6 <- rt("table6_threshold_sensitivity")[stat == "bw_joint"][, pct := as.numeric(sub("th.*", "", spec))]
yr <- rt("tableS_year_by_year")[stat == "bw_joint"]
trend <- function(d, x, col, xlab, title) {
  ggplot(d, aes(.data[[x]], est)) +
    geom_hline(yintercept = 1, colour = REF, linewidth = 0.35, linetype = 2) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = col, alpha = 0.16) +
    geom_line(colour = col, linewidth = 0.7) + geom_point(colour = col, size = 1.8) +
    geom_text(aes(label = f2s(est)), vjust = -1.1, size = LBL, colour = INK) +
    scale_x_continuous(breaks = d[[x]], expand = expansion(mult = 0.07)) +
    scale_y_continuous(limits = c(0, 7), breaks = c(0, 1, 2, 4, 6), expand = expansion(c(0, 0))) +
    labs(x = xlab, y = "Black/White joint ratio", title = title) + no_xgrid
}
p5a <- trend(t6, "pct", GRP[["White"]], "Within-metro exceedance percentile", ttl("a", "Hotspot threshold"))
p5b <- trend(yr, "year", GRP[["Asian"]], "Summer", ttl("b", "Single summers"))

s1 <- rt("tableS1_sensitivity_specifications")
lab_map <- c("Primary: FAQSD PM2.5 + MODIS LST" = "Primary (FAQSD + MODIS LST)",
             "ACAG V5 summer PM2.5 + MODIS LST" = "ACAG V5 PM2.5",
             "Di et al. PM2.5 (2015-16) + MODIS LST" = "Di et al. PM2.5 (2015–16)",
             "FAQSD PM2.5, smoke days removed + MODIS LST" = "Smoke days removed",
             "Ozone (MDA8) in place of PM2.5 + MODIS LST" = "Ozone instead of PM2.5",
             "FAQSD PM2.5 + PRISM Tmax" = "PRISM air Tmax",
             "FAQSD PM2.5 + Daymet Tmax" = "Daymet air Tmax",
             "FAQSD PM2.5 + PRISM heat index" = "PRISM heat index",
             "Group-population weighting" = "Group-population weights",
             "Predominance threshold 60%" = "Predominance ≥60%",
             "Predominance threshold 40%" = "Predominance ≥40%",
             "National PM2.5 threshold, local heat" = "National PM2.5 threshold",
             "National thresholds, both stressors" = "National thresholds, both")
blk <- c(rep("Pollution surface", 5), rep("Air temperature", 3), rep("Group definition", 3), rep("National thresholds", 2))
names(blk) <- names(lab_map)
f5 <- s1[stat %in% c("bw_joint", "holc_or") & spec %in% names(lab_map)]
f5[, `:=`(lab = factor(lab_map[spec], rev(lab_map)), block = factor(blk[spec], unique(blk)))]
f5[, kind := fcase(grepl("^Primary", spec), "primary", block == "Air temperature", "air",
                   block == "National thresholds", "national", default = "other")]
KIND <- c(primary = INK, other = LGREY, air = ACC_AIR, national = ACC_NAT)
f5[, `:=`(lo_c = pmax(lo, 0.1), hi_c = pmin(hi, 30))]          # display only; truncation stated in caption
forest <- function(st, title, names = TRUE, strips = FALSE) {
  d <- f5[stat == st]
  ggplot(d, aes(est, lab, colour = kind)) +
    geom_vline(xintercept = 1, colour = REF, linewidth = 0.35, linetype = 2) +
    geom_errorbar(aes(xmin = lo_c, xmax = hi_c), width = 0, orientation = "y", linewidth = 0.6) +
    geom_point(aes(shape = kind == "primary"), size = 2) +
    geom_text(aes(x = 180, label = f2s(est)), hjust = 1, size = LBL, colour = INK) +
    facet_grid(block ~ ., scales = "free_y", space = "free_y") +
    scale_x_log10(limits = c(0.1, 200), breaks = c(0.1, 0.3, 1, 3, 10, 30), labels = c("0.1", "0.3", "1", "3", "10", "30")) +
    scale_colour_manual(values = KIND, guide = "none") + scale_shape_manual(values = c(`TRUE` = 18, `FALSE` = 16), guide = "none") +
    labs(x = "Estimate (95% CI, log scale)", y = NULL, title = title) + no_ygrid +
    theme(strip.text.y = if (strips) element_text(angle = 0, hjust = 0, size = 6.5, face = "bold", colour = SUB) else element_blank(),
          axis.text.y = if (names) element_text(size = 6.5) else element_blank(),
          axis.ticks.y = if (names) element_line(colour = FRAME, linewidth = 0.35) else element_blank())
}
p5c <- forest("bw_joint", ttl("c", "Black/White joint ratio"), names = TRUE, strips = FALSE)
p5d <- forest("holc_or", ttl("d", "HOLC D vs A adjusted OR"), names = FALSE, strips = TRUE)
top5 <- wrap_elements(full = (p5a | p5b) + plot_layout(widths = c(1.2, 1)))
fig5 <- top5 / ((p5c | p5d) + plot_layout(widths = c(1.25, 1))) + plot_layout(heights = c(0.8, 1.6))
save_fig(fig5, "fig5_robustness", h = MM(190))

msg("C1 done")
