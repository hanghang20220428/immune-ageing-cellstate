# 08_L4_panels.R
# Figure 4 panels: age-stratified enrichment, subtype ranking, Kitagawa share,
# component driver.
#
# ============================================================
#
# ============================================================

# set PROJ_ROOT to your working copy before running
PROJ_ROOT <- Sys.getenv("PROJ_ROOT", ".")
setwd(PROJ_ROOT)
source("00_theme.R")
# add a local library path if your packages sit outside the default
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(grid)
})

OUTD  <- "C:/aging_proj"                  # PDF/SVG
PNGD  <- "C:/aging_proj/5.0results"
DIR   <- "C:/aging_proj/5.0results"
BASE  <- 9
YTXT  <- 8

C_ENR   <- MUTED_DIR[["enriched"]]
C_DEP   <- MUTED_DIR[["depleted"]]
C_NS    <- MUTED_DIR[["ns"]]
C_MAIN  <- MUTED[["teal"]]
C_PLUM  <- MUTED[["plum"]]
C_TEXT  <- NEUTRAL[["ink"]]

stopifnot(is.function(save_split))

# ------------------------------------------------------------
# ------------------------------------------------------------
g_all   <- fread(file.path(DIR, "L3_scDRS_group_all.csv"))
g_adj   <- fread(file.path(DIR, "L3_scDRS_group_all_adjprop.csv"))
tsub    <- fread(file.path(DIR, "L3_scDRS_Tsub_all.csv"))
strat   <- fread(file.path(DIR, "L3_scDRS_Tsub_stratified.csv"))
kitag   <- fread(file.path(DIR, "7.1kitagawa.csv"))
intr    <- fread(file.path(DIR, "7.1intrinsic.csv"))
intr_b  <- fread(file.path(DIR, "7.1bintrinsic_robust_summary.csv"))
cault   <- fread(file.path(DIR, "5.31cauchy_all.csv"))
cshare  <- fread(file.path(DIR, "5.32cauchy_component_share.csv"))
naive   <- fread(file.path(DIR, "7.2naive_test.csv"))
artf    <- fread(file.path(DIR, "L3_scDRS_Tsub_artifact_check.csv"))
conf    <- fread(file.path(DIR, "L3_scDRS_Tsub_confound.csv"))
dshift  <- fread(file.path(DIR, "L3_scDRS_Tsub_depth_rank_shift.csv"))

cat("[1] reading: group", nrow(g_all), "| Tsub", nrow(tsub), "| kitagawa", nrow(kitag),
    "| cauchy", nrow(cault), "\n")

grp <- g_all[annotation == "group" & !is.na(group)]
grp_adj <- g_adj[annotation == "group" & !is.na(group)]
tsub_grp <- tsub[annotation == "group" & !is.na(group)]
cat("status message", paste(grp$group, collapse = " > "), "\n")

# ------------------------------------------------------------
# ------------------------------------------------------------
gord4 <- c("Old", "Young", "Frail", "Cord blood")
gg <- merge(grp[, .(group, n_cell, mcz = assoc_mcz, mcp = assoc_mcp,
                    fdr = assoc_fdr, lab = assoc_label)],
            grp_adj[, .(group, mcz_adj = assoc_mcz, fdr_adj = assoc_fdr)],
            by = "group", all.x = TRUE)
gg[, group := factor(group, levels = rev(gord4))]
gg[, dir := fifelse(fdr < 0.05 & mcz > 0, "enriched",
             fifelse(fdr < 0.05 & mcz < 0, "depleted", "ns"))]
gg[, dir := factor(dir, levels = c("enriched", "depleted", "ns"))]
gg[, star := fcase(fdr < 0.01, "**", fdr < 0.05, "*", default = "")]
gg[, lab_txt := paste0(as.character(group), "  (n=", formatC(n_cell, format = "d",
                            big.mark = ","), ")", star)]

ggl <- melt(gg[, .(group, dir, `Raw (no covariate)` = mcz,
                   `Adj. cell composition` = mcz_adj)],
            id.vars = c("group", "dir"), variable.name = "model", value.name = "mcz")
ggl[, model := factor(model, levels = c("Raw (no covariate)", "Adj. cell composition"))]

pg <- ggplot() +
  geom_vline(xintercept = 0, colour = NEUTRAL[["grey6"]], linewidth = 0.45) +
  geom_line(data = ggl, aes(mcz, group, group = group),
            colour = NEUTRAL[["grey6"]], linewidth = 0.35) +
  geom_point(data = ggl[model == "Raw (no covariate)"],
             aes(mcz, group, fill = dir), shape = 21, size = 4.3,
             colour = "white", stroke = 0.7) +
  geom_point(data = ggl[model == "Adj. cell composition"],
             aes(mcz, group), shape = 23, size = 3.2,
             fill = "white", colour = NEUTRAL[["grey3"]], stroke = 0.65) +
  geom_text(data = gg, aes(x = 5.85, y = group, label = lab_txt),
            hjust = 0, size = 2.75, colour = C_TEXT) +
  scale_fill_manual(values = c(enriched = C_ENR, depleted = C_DEP, ns = C_NS),
                    breaks = c("enriched", "depleted", "ns"),
                    labels = c("Enriched (FDR<0.05)", "Depleted (FDR<0.05)", "Not significant"),
                    name = "Association", drop = FALSE) +
  scale_x_continuous(limits = c(-3.2, 11.4), breaks = c(-3, -1.5, 0, 3, 6),
                     expand = expansion(0)) +
  labs(x = "scDRS association score (mcz, within-class)",
       y = NULL,
       title = "TL genetic score enrichment across the four age strata",
       subtitle = paste0("Whole-PBMC scDRS (8 cell types, collapsed within class). ",
                         "Circle = raw; diamond = adjusted for cell-type proportion. ",
                         "** FDR<0.01")) +
  theme_aging(grid = "x", base_size = BASE) +
  theme(axis.text.y = element_text(size = YTXT + 0.4, face = "bold"),
        axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        legend.key.size = unit(11, "pt"), legend.text = element_text(size = 7),
        legend.title = element_text(size = 7.4),
        plot.title = element_text(size = 12.5, face = "bold"),
        plot.subtitle = element_text(size = 7.0, lineheight = 1.15),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
ts <- tsub[annotation == "Tsubtype" & !is.na(Tsubtype)]
ts <- merge(ts, artf[, .(Tsubtype, mean_prolif)], by = "Tsubtype", all.x = TRUE)
ts[, `:=`(mcz = assoc_mcz, fdr = assoc_fdr)]
ts <- ts[order(-mcz)]
ts[, Tsubtype := factor(Tsubtype, levels = rev(Tsubtype))]
ts[, dir := fifelse(fdr < 0.05 & mcz > 0, "enriched",
             fifelse(fdr < 0.05 & mcz < 0, "depleted", "ns"))]
ts[, dir := factor(dir, levels = c("enriched", "depleted", "ns"))]
ts[, star := fcase(fdr < 0.01, "**", fdr < 0.05, "*", default = "")]
ts[, is_prolif := !is.na(mean_prolif) & mean_prolif > 0.3]

ph <- ggplot(ts, aes(mcz, Tsubtype)) +
  geom_vline(xintercept = 0, colour = NEUTRAL[["grey6"]], linewidth = 0.45) +
  geom_segment(aes(x = 0, xend = mcz, y = Tsubtype, yend = Tsubtype,
                   colour = dir), linewidth = 0.75) +
  geom_point(aes(fill = dir), shape = 21, size = 3.3,
             colour = "white", stroke = 0.6) +
  geom_point(data = ts[is_prolif == TRUE],
             shape = 0, size = 5.2, colour = NEUTRAL[["grey2"]], stroke = 0.65) +
  geom_text(aes(label = star), vjust = 0.72, hjust = -0.85, size = 3,
            colour = C_TEXT, fontface = "bold") +
  scale_colour_manual(values = c(enriched = C_ENR, depleted = C_DEP, ns = C_NS),
                      guide = "none") +
  scale_fill_manual(values = c(enriched = C_ENR, depleted = C_DEP, ns = C_NS),
                    breaks = c("enriched", "depleted", "ns"),
                    labels = c("Enriched (FDR<0.05)", "Depleted (FDR<0.05)", "Not significant"),
                    name = "Association", drop = FALSE) +
  scale_x_continuous(limits = c(-3.4, 4.6), breaks = c(-3, -1.5, 0, 1.5, 3, 4.5),
                     expand = expansion(0)) +
  labs(x = "scDRS association score (mcz, within-subtype)", y = NULL,
       title = "TL genetic score across the 18 T-cell subtypes",
       subtitle = paste0("Control set matched within T cells; z scores NOT comparable to the ",
                         "whole-PBMC panel.\n** FDR<0.01, * FDR<0.05.  Boxed = high ",
                         "proliferation (technical outlier, not a biological call)")) +
  theme_aging(grid = "x", base_size = BASE) +
  theme(axis.text.y = element_text(size = 7.2),
        axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        legend.key.size = unit(11, "pt"), legend.text = element_text(size = 7),
        legend.title = element_text(size = 7.4),
        plot.title = element_text(size = 12.5, face = "bold"),
        plot.subtitle = element_text(size = 7.0, lineheight = 1.15),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
kd <- melt(kitag[, .(contrast, total = delta_total,
                     intrinsic, intrinsic_lo, intrinsic_hi,
                     composition, composition_lo, composition_hi)],
           id.vars = "contrast",
           measure.vars = list(est = c("intrinsic", "composition"),
                               lo  = c("intrinsic_lo", "composition_lo"),
                               hi  = c("intrinsic_hi", "composition_hi")))
kd[, comp := rep(c("Intrinsic (cell-state)", "Composition (cell-share)"), each = nrow(kitag))]
kd[, comp := factor(comp, levels = c("Intrinsic (cell-state)", "Composition (cell-share)"))]
kd[, contrast := gsub("_", " ", contrast)]
kd[, contrast := gsub("vs", "vs ", contrast)]
kd[, contrast := factor(contrast, levels = rev(unique(kd$contrast[order(kd$est)])))]
sh <- kitag[, .(contrast = gsub("vs", "vs ", gsub("_", " ", contrast)),
                share_intrinsic, share_composition)]
sh[, contrast := factor(contrast, levels = levels(kd$contrast))]

pi <- ggplot(kd, aes(est, contrast, colour = comp)) +
  geom_vline(xintercept = 0, colour = NEUTRAL[["grey5"]],
             linewidth = 0.45, linetype = "22") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.16, linewidth = 0.7) +
  geom_point(size = 3.2, shape = 18) +
  geom_text(data = sh, aes(x = 0.86, y = contrast,
                           label = sprintf("intrinsic %s%%", round(100 * share_intrinsic, 1))),
            hjust = 0, size = 2.6, colour = NEUTRAL[["mut"]], show.legend = FALSE) +
  scale_colour_manual(values = c(`Intrinsic (cell-state)` = C_MAIN,
                                 `Composition (cell-share)` = C_PLUM),
                      name = "Decomposition") +
  scale_x_continuous(limits = c(-0.78, 1.52), breaks = c(-0.6, -0.3, 0, 0.3, 0.6),
                     expand = expansion(0)) +
  labs(x = "Contribution to the total scDRS difference (mcz units)", y = NULL,
       title = "Kitagawa decomposition of the age contrast",
       subtitle = paste0("Intrinsic (within-cell-type shift) vs composition (cell-share) parts; ",
                         "bars = 95% CI. Intrinsic dominates and never crosses zero.")) +
  theme_aging(grid = "x", base_size = BASE) +
  theme(axis.text.y = element_text(size = 7.4),
        axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        legend.key.size = unit(11, "pt"), legend.text = element_text(size = 7),
        legend.title = element_text(size = 7.4),
        plot.title = element_text(size = 12.5, face = "bold"),
        plot.subtitle = element_text(size = 7.0, lineheight = 1.15),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
loo <- intr_b[!is.na(rho_loo_full), .(Tsubtype,
              full = rho_loo_full, rare = rho_loo_rarefied30, exc = rho_loo_exCord,
              pasta = rho_pasta_full)]
loo <- loo[order(-full)]
loo[, Tsubtype := factor(Tsubtype, levels = rev(Tsubtype))]
lool <- melt(loo, id.vars = "Tsubtype", variable.name = "setting", value.name = "rho")
lool[, setting := factor(setting, levels = c("full", "rare", "exc", "pasta"),
                         labels = c("Full (n=17 donors)", "Rarefied (30 cells/type)",
                                    "Excl. cord blood", "vs Pasta clock"))]
pj1 <- ggplot(lool, aes(rho, Tsubtype, colour = setting, shape = setting)) +
  geom_vline(xintercept = 0, colour = NEUTRAL[["grey6"]], linewidth = 0.4) +
  geom_point(size = 2.4, stroke = 0.4) +
  scale_colour_manual(values = c(`Full (n=17 donors)` = C_MAIN,
                                 `Rarefied (30 cells/type)` = MUTED[["sage"]],
                                 `Excl. cord blood` = MUTED[["ochre"]],
                                 `vs Pasta clock` = C_PLUM),
                      name = "Setting") +
  scale_shape_manual(values = c(16, 17, 15, 18), name = "Setting") +
  scale_x_continuous(limits = c(0.3, 1.05), breaks = c(0.4, 0.6, 0.8, 1.0)) +
  labs(x = "Spearman rho (intrinsic axis reproducibility)", y = NULL,
       title = "Intrinsic axis is reproducible across perturbations",
       subtitle = "donor leave-one-out, rarefaction, cord-blood exclusion, and an independent clock") +
  theme_aging(grid = "x", base_size = BASE) +
  theme(axis.text.y = element_text(size = 6.6),
        legend.key.size = unit(10, "pt"), legend.text = element_text(size = 6.4),
        legend.title = element_text(size = 6.8),
        plot.title = element_text(size = 10.4, face = "bold"),
        plot.subtitle = element_text(size = 6.4, lineheight = 1.15),
        plot.margin = margin(3, 4, 3, 3))

st <- melt(strat[, .(Tsubtype, Old = assoc_mcz_Old, Young = assoc_mcz_Young)],
           id.vars = "Tsubtype", variable.name = "grp", value.name = "mcz")
st[, grp := factor(grp, levels = c("Old", "Young"))]
pj2 <- ggplot(st, aes(mcz, grp, fill = grp)) +
  geom_vline(xintercept = 0, colour = NEUTRAL[["grey6"]], linewidth = 0.4) +
  geom_boxplot(width = 0.5, outlier.shape = NA, linewidth = 0.4,
               colour = NEUTRAL[["grey3"]], alpha = 0.85) +
  geom_jitter(height = 0.14, size = 1.1, colour = NEUTRAL[["grey1"]], alpha = 0.75) +
  scale_fill_manual(values = c(Old = MUTED_GROUP[["Old"]], Young = MUTED_GROUP[["Young"]]),
                    guide = "none") +
  scale_x_continuous(limits = c(-3.4, 5.8), breaks = c(-3, 0, 3)) +
  labs(x = "mcz (recomputed within each age group)", y = NULL,
       title = "Ranking reproduces within each age group",
       subtitle = "Spearman rho = 0.746 between Old-only and Young-only scores") +
  theme_aging(grid = "x", base_size = BASE) +
  theme(axis.text.y = element_text(size = 7.4, face = "bold"),
        axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        plot.title = element_text(size = 10.4, face = "bold"),
        plot.subtitle = element_text(size = 6.4, lineheight = 1.15),
        plot.margin = margin(3, 4, 3, 3))

cm <- conf[, .(Tsubtype, raw = rank_raw, adj = rank_adj)]
cml <- melt(cm, id.vars = "Tsubtype", variable.name = "scoring", value.name = "rank")
cml[, scoring := factor(scoring, levels = c("raw", "adj"),
                        labels = c("Raw score", "Adjusted"))]
pj3 <- ggplot(cml, aes(scoring, rank, group = Tsubtype)) +
  geom_line(colour = NEUTRAL[["grey6"]], linewidth = 0.35) +
  geom_point(size = 1.8, colour = C_MAIN) +
  scale_y_reverse(breaks = c(1, 6, 12, 18)) +
  labs(x = NULL, y = "Rank (1 = highest mcz)",
       title = "Covariate adjustment barely moves the ranking",
       subtitle = paste0("donor/age/depth adjusted; eta2 0.0215 -> 0.0082 under depth ",
                         "matching, all p < 1e-68")) +
  theme_aging(grid = "y", base_size = BASE) +
  theme(axis.text.x = element_text(size = 7),
        plot.title = element_text(size = 10.4, face = "bold"),
        plot.subtitle = element_text(size = 6.4, lineheight = 1.15),
        plot.margin = margin(3, 4, 3, 3))

ds <- copy(intr_b)
dspath <- file.path(DIR, "L3_scDRS_Tsub_depth_sensitivity.csv")
if (file.exists(dspath)) {
  ds <- fread(dspath)
  ds[, analysis := factor(analysis, levels = rev(analysis))]
  pj4 <- ggplot(ds, aes(eta2, analysis)) +
    geom_col(fill = C_MAIN, width = 0.66) +
    geom_text(aes(label = sprintf("%.4f", eta2)), hjust = -0.2, size = 2.5,
              colour = C_TEXT) +
    scale_x_continuous(limits = c(0, 0.045), breaks = c(0, 0.01, 0.02, 0.03, 0.04),
                       expand = expansion(0)) +
    labs(x = "eta2 (subtype effect, all p < 1e-60)", y = NULL,
         title = "Subtype effect survives every depth control",
         subtitle = "cell-level ANOVA; effect shrinks but stays highly significant") +
    theme_aging(grid = "x", base_size = BASE) +
    theme(axis.text.y = element_text(size = 6.2),
          plot.title = element_text(size = 10.4, face = "bold"),
          plot.subtitle = element_text(size = 6.4, lineheight = 1.15),
          plot.margin = margin(3, 4, 3, 3))
} else {
  pj4 <- ggplot() + theme_void() +
    annotate("text", 0, 0, label = "depth_sensitivity.csv missing", size = 3)
}

pj <- (pj1 | pj2) / (pj3 | pj4) +
  plot_annotation(title = "Robustness of the T-cell scDRS result",
                  subtitle = paste0("four orthogonal checks: donor resampling, ",
                                    "stratification, covariate adjustment, sequencing depth"),
                  theme = theme(plot.title = element_text(size = 13, face = "bold",
                                                          colour = C_TEXT, family = "Arial"),
                                plot.subtitle = element_text(size = 7.6,
                                                             colour = NEUTRAL[["mut"]],
                                                             family = "Arial")))

# ------------------------------------------------------------
# ------------------------------------------------------------
ev <- copy(cshare)
ev[, nlogp_cauchy := -log10(p_cauchy)]
ev[, celltype := factor(celltype, levels = rev(celltype[order(-nlogp_cauchy)]))]
ev[, driver_lab := gsub("_", " ", driver)]

pk <- ggplot(ev, aes(celltype, driver_lab)) +
  geom_tile(aes(fill = nlogp_cauchy), colour = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.1f", nlogp_cauchy)), size = 2.3,
            colour = ifelse(ev$nlogp_cauchy > 2.4, "white", C_TEXT)) +
  scale_fill_gradientn(colours = ramp_muted(7),
                       name = "log10 Cauchy p",
                       limits = c(0, max(ev$nlogp_cauchy))) +
  labs(x = NULL, y = NULL,
       title = "Which component carries each Cauchy signal?",
       subtitle = paste0("cell = -log10 Cauchy p; rows split by whether scDRS or MAGMA ",
                         "dominates. share_magma ~0.98 everywhere => MAGMA-driven")) +
  theme_aging(grid = "none", base_size = BASE) +
  theme(axis.text.x = element_text(size = 7, angle = 30, hjust = 1),
        axis.text.y = element_text(size = 7),
        legend.key.size = unit(10, "pt"), legend.text = element_text(size = 6.4),
        legend.title = element_text(size = 6.8),
        plot.title = element_text(size = 12.5, face = "bold"),
        plot.subtitle = element_text(size = 7.0, lineheight = 1.15),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
PANELS <- list(
  PG_age_strata_enrichment = list(p = pg,  w = 8.4, h = 4.4),
  PH_tsubtype_ranking      = list(p = ph,  w = 7.2, h = 6.2),
  PI_kitagawa_share        = list(p = pi,  w = 7.6, h = 4.2),
  PJ_robustness_quad       = list(p = pj,  w = 12.6, h = 8.4),
  PK_component_driver      = list(p = pk,  w = 7.4, h = 4.4)
)
STEM <- "Fig4L4"
cat("status message", OUTD, "| PNG ->", PNGD, "===\n")
allf <- character(0)
for (nm in names(PANELS)) {
  cfg <- PANELS[[nm]]
  f <- save_split(cfg$p, paste0(STEM, "_", nm), cfg$w, cfg$h)
  allf <- c(allf, f)
  cat(sprintf("  [OK] %-26s %4.1f x %4.1f in\n", nm, cfg$w, cfg$h))
}
cat("status message", length(allf), "status message")

# ------------------------------------------------------------
# ------------------------------------------------------------
out <- copy(gg)[order(group)]
fwrite(out, file.path(DIR, "L4_scDRS_group_summary.csv"))
cat("[L4] -> L4_scDRS_group_summary.csv\n")
print(out[, .(group, n_cell, mcz, fdr, dir, mcz_adj, fdr_adj)])
