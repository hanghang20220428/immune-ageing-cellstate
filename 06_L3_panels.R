# 06_L3_panels.R
# Figure S10 panels: chromatin-state support, enhancer hits, four-way
# concordance, UpSet of active genes.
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

OUTD <- PROJ_ROOT
DIR  <- file.path(PROJ_ROOT, "5.0results")
BASE <- 9
YTXT <- 8

# ------------------------------------------------------------
# ------------------------------------------------------------
exp_cr <- fread(file.path(DIR, "L3_chromatin_overlap.csv"))
out_cr <- fread(file.path(DIR, "L3_outcome_chromatin.csv"))
lead   <- fread(file.path(DIR, "L3_lead_snps_hg19.csv"))
olead  <- fread(file.path(DIR, "L3_outcome_lead_snps.csv"))
cis    <- fread(file.path(DIR, "2.16panel_cis_coloc_summary.csv"))
cat("status message", nrow(exp_cr), "status message", nrow(out_cr),
    "| lead SNP", nrow(lead), "status message", nrow(olead), "\n")

gord <- cis[order(factor(coloc_status_v2,
                         levels = c("suggestive_both_sources", "source_discordant",
                                    "not_colocalized_independent_signals",
                                    "no_outcome_signal_in_window")),
                 -as.numeric(dir_agree_frac)), gene]
cat("status message", paste(gord, collapse = " > "), "\n")

CELL_ORDER <- c("CD4_Tmem", "T_cell", "CD4_T", "Treg", "CD4_Tmem2",
                "CD8_Tmem", "CD8_Tnaive", "CD8_Teff")

##    Promoter #805484 / Enhancer #C777AC / Bivalent #E9D283 /
##    Repressed #BEBEC4 / Heterochromatin #767980
stopifnot(exists("CLS_COL"), exists("CLS_ORDER"))
scale_cls <- function(show = TRUE) {
  if (!show) {
    return(scale_fill_manual(values = CLS_COL, drop = FALSE, limits = CLS_ORDER,
                             na.value = "#F1F1F3", guide = "none"))
  }
  scale_fill_manual(values = CLS_COL, drop = FALSE,
                    breaks = rev(CLS_ORDER), limits = CLS_ORDER,
                    na.value = "#F1F1F3",
                    name = "Chromatin class",
                    guide = guide_legend(reverse = FALSE, ncol = 1, byrow = TRUE,
                                         override.aes = list(shape = 22, size = 3.4,
                                                             colour = NA)))
}

legend_block <- function(labs = rev(CLS_ORDER), cols = CLS_COL[rev(CLS_ORDER)],
                         ttl = "Chromatin class", fs = 2.9, tfs = 3.3) {
  d <- data.table(lab = factor(labs, levels = labs), y = seq_along(labs), col = cols)
  ggplot(d, aes(0.55, y)) +
    geom_tile(width = 0.30, height = 0.62, fill = d$col, colour = NA) +
    geom_text(aes(x = 0.80, label = lab), hjust = 0, size = fs,
              colour = NEUTRAL[["ink"]], family = "Arial") +
    annotate("text", x = 0.35, y = length(labs) + 0.95, label = ttl, hjust = 0,
             size = tfs, fontface = "bold", colour = NEUTRAL[["ink"]], family = "Arial") +
    scale_x_continuous(limits = c(0.3, 3.4), expand = expansion(0)) +
    scale_y_continuous(limits = c(0.35, length(labs) + 1.5), expand = expansion(0)) +
    theme_void(base_size = BASE) +
    theme(plot.margin = margin(0, 0, 0, 0))
}

STATE_CLS <- c(
  `1_TssA` = "Promoter", `2_TssAFlnk` = "Promoter", `3_TxFlnk` = "Promoter",
  `4_Tx` = "Promoter", `5_TxWk` = "Promoter",
  `6_EnhG` = "Enhancer", `7_Enh` = "Enhancer",
  `10_TssBiv` = "Bivalent", `11_BivFlnk` = "Bivalent", `12_EnhBiv` = "Bivalent",
  `13_ReprPC` = "Repressed", `14_ReprPCWk` = "Repressed", `15_Quies` = "Repressed",
  `8_ZNF/Rpts` = "Heterochromatin", `9_Het` = "Heterochromatin")
state_lab <- function(s) {
  ifelse(is.na(s), "not covered", sub("^[0-9]+_", "", s))
}

# ------------------------------------------------------------
# ------------------------------------------------------------
pick_best <- function(dt, idcols) {
  dt[order(-pp_h4_top)][!duplicated(paste(gene, cell))]
}

annot_cls <- function(dt) {
  cls <- unname(STATE_CLS[as.character(dt$state)])
  dt[, cls  := factor(cls, levels = CLS_ORDER)]
  dt[, Gene := factor(gene, levels = rev(gord))]
  dt[, Cell := factor(cell, levels = CELL_ORDER)]
  dt[, is_active := cls %in% c("Promoter", "Enhancer")]
  dt[]
}

exp_best <- annot_cls(pick_best(exp_cr))
out_best <- annot_cls(copy(out_cr))
cat("status message",
    sum(is.na(exp_best$cls)), "/", sum(is.na(out_best$cls)), "\n")
stopifnot(sum(is.na(exp_best$cls)) == 0, sum(is.na(out_best$cls)) == 0)

# ------------------------------------------------------------
# ------------------------------------------------------------
heat_state <- function(dt, ttl, sub, with_label = TRUE) {
  dt <- copy(dt)
  dt[, sal := factor(state_lab(state),
                     levels = c("TssA", "TssAFlnk", "TxFlnk", "Tx", "TxWk",
                                "EnhG", "Enh", "TssBiv", "BivFlnk", "EnhBiv",
                                "ReprPC", "ReprPCWk", "Quies", "Het", "ZNF/Rpts"))]
  p <- ggplot(dt, aes(Cell, Gene, fill = cls)) +
    geom_tile(colour = "white", linewidth = 0.9)
  if (with_label) {
    dt[, abbr := substr(sub("^[0-9]+_", "", state), 1, 7)]
    p <- p + geom_text(data = dt, aes(label = abbr), size = 2.15,
                       colour = "white", show.legend = FALSE)
  }
  p +
    scale_cls(show = FALSE) +
    scale_x_discrete(position = "top") +
    coord_equal() +
    labs(x = NULL, y = NULL, title = ttl, subtitle = sub) +
    theme_aging(grid = "none", base_size = BASE) +
    theme(axis.text.x.top = element_text(size = 6.6, angle = 45, hjust = 0),
          axis.text.y = element_text(size = YTXT),
          axis.line = element_blank(), axis.ticks = element_blank(),
          legend.key.size = unit(11, "pt"),
          legend.text = element_text(size = 6.8),
          legend.title = element_text(size = 7.4),
          plot.title = element_text(size = 13, face = "bold"),
          plot.subtitle = element_text(size = 7.4),
          plot.margin = margin(4, 6, 4, 4))
}

p1 <- heat_state(exp_best,
  "Chromatin state at the exposure lead SNP",
  paste0("cis lead SNP per gene (source with the highest PP.H4) x 8 immune Roadmap ",
         "chromHMM tracks; label = 15-state call"))
p2 <- heat_state(out_best,
  "Chromatin state at the outcome lead SNP",
  paste0("mtDNA-CN GWAS (GCST90840190) minimum-p SNP within each gene's +/- 100 kb window, ",
         "same 8 tracks"))

# ------------------------------------------------------------
# ------------------------------------------------------------
act <- rbind(
  exp_best[, .(n_active = sum(is_active), src = "Exposure\n(cis eQTL lead SNP)"), by = gene],
  out_best[, .(n_active = sum(is_active), src = "Outcome\n(mtDNA-CN lead SNP)"), by = gene])
act[, Gene := factor(gene, levels = rev(gord))]
act[, src := factor(src, levels = c("Exposure\n(cis eQTL lead SNP)",
                                    "Outcome\n(mtDNA-CN lead SNP)"))]
p3 <- ggplot(act, aes(n_active, Gene, fill = src)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.66) +
  geom_text(aes(label = n_active), position = position_dodge(width = 0.72),
            hjust = -0.35, size = 2.7, colour = NEUTRAL[["ink"]]) +
  geom_vline(xintercept = 8, colour = NEUTRAL[["grey5"]],
             linewidth = 0.45, linetype = "22") +
  scale_fill_manual(values = unname(SIDE_COL[c(1, 2)]), name = "Signal side") +
  scale_x_continuous(limits = c(0, 8.9), breaks = c(0, 2, 4, 6, 8),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Immune cells with an active promoter or enhancer", y = NULL,
       title = "Regulatory support on both sides of the locus",
       subtitle = "8 Roadmap immune tracks; grey line marks all 8 cells") +
  theme_aging(grid = "x", base_size = BASE) +
  theme(axis.text.y = element_text(size = YTXT), axis.line.y = element_blank(),
        axis.ticks.y = element_blank(), legend.key.size = unit(11, "pt"),
        plot.title = element_text(size = 13, face = "bold"),
        plot.subtitle = element_text(size = 7.6),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
comp <- rbind(
  exp_best[, .N, by = .(gene, cls)][, src := "Exposure"],
  out_best[, .N, by = .(gene, cls)][, src := "Outcome"])
comp[, Gene := factor(gene, levels = rev(gord))]
comp[, src := factor(src, levels = c("Exposure", "Outcome"))]
comp[, cls := factor(cls, levels = CLS_ORDER)]
comp <- comp[!is.na(cls)]
p4 <- ggplot(comp, aes(N, Gene, fill = cls)) +
  geom_col(width = 0.72) +
  facet_wrap(~ src, nrow = 1) +
  scale_cls(show = FALSE) +
  scale_x_continuous(limits = c(0, 8), breaks = c(0, 2, 4, 6, 8),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Immune cells (of 8)", y = NULL,
       title = "Chromatin-class composition of the lead-SNP regions",
       subtitle = "stacked count across the 8 immune Roadmap tracks") +
  theme_aging(grid = "x", base_size = BASE) +
  theme(axis.text.y = element_text(size = YTXT), axis.line.y = element_blank(),
        axis.ticks.y = element_blank(),
        strip.text = element_text(size = 8, face = "bold"),
        strip.background = element_blank(),
        legend.key.size = unit(11, "pt"),
        legend.text = element_text(size = 6.8),
        plot.title = element_text(size = 13, face = "bold"),
        plot.subtitle = element_text(size = 7.6),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
ENH_SET <- names(STATE_CLS)[STATE_CLS == "Enhancer"]      # 6_EnhG, 7_Enh
enh <- rbind(
  exp_cr[state %in% ENH_SET,
         .(gene, source, cell, top_snp, state, src = "Exposure")],
  out_cr[state %in% ENH_SET,
         .(gene, source = "mtDNA-CN GWAS", cell, top_snp = out_lead_pos,
           state, src = "Outcome")])
cat("status message", nrow(enh),
    "status message", sum(enh$src == "Exposure"), "status message", sum(enh$src == "Outcome"), ")\n")

enh[, Gene := factor(gene, levels = rev(gord))]
enh[, Cell := factor(cell, levels = CELL_ORDER)]
enh[, src := factor(src, levels = c("Exposure", "Outcome"))]
enh[, state_lab := sub("^[0-9]+_", "", state)]
enh[, key := sprintf("%s  %s  %s", gene, top_snp, state_lab)]
kset <- enh[order(as.integer(Gene), as.integer(Cell))]
enh[, key := factor(key, levels = rev(unique(kset$key)))]
hitl <- enh[, .(gene, key, cell, src)]

p5 <- ggplot(hitl, aes(x = cell, y = key)) +
  geom_tile(data = CJ(cell = factor(CELL_ORDER, levels = CELL_ORDER),
                      key = factor(levels(hitl$key), levels = levels(hitl$key)),
                      sorted = FALSE)[, cell := factor(cell, levels = CELL_ORDER)],
            fill = "#F1F1F3", colour = "white", linewidth = 0.8) +
  geom_tile(aes(fill = src), colour = "white", linewidth = 0.8) +
  geom_text(aes(label = ifelse(src == "Outcome", "O", "E")),
            colour = "white", size = 2.5, fontface = "bold") +
  scale_fill_manual(values = c(Exposure = unname(SIDE_COL[1]),
                               Outcome  = unname(SIDE_COL[2])),
                    name = "Signal side", na.value = "#F1F1F3") +
  scale_x_discrete(position = "top", drop = FALSE,
                   limits = CELL_ORDER, expand = expansion(add = 0)) +
  labs(x = NULL, y = NULL,
       title = "Enhancer-state hits at the lead SNPs",
       subtitle = paste0("(gene x track) pairs where the lead SNP sits in 6_EnhG / 7_Enh;  ",
                         "E = exposure, O = outcome, grey = not an enhancer")) +
  theme_aging(grid = "none", base_size = BASE) +
  theme(axis.text.x.top = element_text(size = 6.6, angle = 45, hjust = 0),
        axis.text.y = element_text(size = 6.2, lineheight = 0.95, family = "Consolas"),
        axis.line = element_blank(), axis.ticks = element_blank(),
        legend.key.size = unit(11, "pt"),
        legend.text = element_text(size = 6.8),
        plot.title = element_text(size = 13, face = "bold"),
        plot.subtitle = element_text(size = 6.8),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
bycell <- rbind(
  exp_best[, .N, by = .(Cell, cls)][, src := "Exposure"],
  out_best[, .N, by = .(Cell, cls)][, src := "Outcome"])
bycell <- bycell[!is.na(cls)]
bycell[, cls := factor(cls, levels = CLS_ORDER)]
p6 <- ggplot(bycell, aes(Cell, N, fill = cls)) +
  geom_col(width = 0.74) +
  facet_wrap(~ src, nrow = 1) +
  scale_cls(show = FALSE) +
  scale_y_continuous(limits = c(0, 9), breaks = c(0, 3, 6, 9),
                     expand = expansion(mult = c(0, 0.03))) +
  labs(x = NULL, y = "Genes (of 8)", fill = "Chromatin class",
       title = "Active chromatin by immune cell type",
       subtitle = "number of the 8 panel genes whose lead SNP is active / bivalent / repressed in each track") +
  theme_aging(grid = "y", base_size = BASE) +
  theme(axis.text.x = element_text(size = 6.8, angle = 45, hjust = 1),
        strip.text = element_text(size = 8, face = "bold"),
        strip.background = element_blank(),
        legend.key.size = unit(11, "pt"),
        legend.text = element_text(size = 6.8),
        plot.title = element_text(size = 13, face = "bold"),
        plot.subtitle = element_text(size = 7.2),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
dc <- merge(exp_best[, .(gene, cell, exp_active = is_active)],
            out_best[, .(gene, cell, out_active = is_active)],
            by = c("gene", "cell"))
dc[, cat4 := fcase(
  exp_active & out_active,   "both active",
  exp_active & !out_active,  "exposure only",
  !exp_active & out_active,  "outcome only",
  default = "neither")]
dc[, cat4 := factor(cat4, levels = c("both active", "exposure only",
                                     "outcome only", "neither"))]
dc[, Gene := factor(gene, levels = rev(gord))]
cnt <- dc[, .N, by = .(Gene, cat4)]
p7 <- ggplot(cnt, aes(N, Gene, fill = cat4)) +
  geom_col(width = 0.68) +
  geom_text(aes(label = N), position = position_stack(vjust = 0.5),
            size = 2.3, colour = "white",
            data = cnt[N >= 2]) +
  scale_fill_manual(values = c(`both active`   = unname(SIDE_COL[1]),
                               `exposure only` = unname(SIDE_COL[2]),
                               `outcome only`  = unname(SIDE_COL[3]),
                               `neither`       = unname(SIDE_COL[4])),
                    name = "Regulatory state") +
  scale_x_continuous(limits = c(0, 8.4), breaks = c(0, 2, 4, 6, 8),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Immune cells (of 8)", y = NULL,
       title = "Do exposure and outcome lead SNPs share an active chromatin state?",
       subtitle = "active = 1_TssA / 2_TssAFlnk / 3_TxFlnk / 4_Tx / 5_TxWk / 6_EnhG / 7_Enh in the same track") +
  theme_aging(grid = "x", base_size = BASE) +
  theme(axis.text.y = element_text(size = YTXT), axis.line.y = element_blank(),
        axis.ticks.y = element_blank(), legend.key.size = unit(11, "pt"),
        legend.text = element_text(size = 6.8),
        legend.title = element_text(size = 7.4),
        plot.title = element_text(size = 12, face = "bold"),
        plot.subtitle = element_text(size = 6.6, lineheight = 1.15),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
lg <- rbind(
  exp_best[, .(gene, cell, src = "Exposure", state, cls)],
  out_best[, .(gene, cell, src = "Outcome", state, cls)])
lg[, Gene := factor(gene, levels = rev(gord))]
lg[, Cell := factor(cell, levels = CELL_ORDER)]
lg[, src := factor(src, levels = c("Outcome", "Exposure"))]
lg[, cls := factor(cls, levels = CLS_ORDER)]
lg[, abbr := substr(sub("^[0-9]+_", "", state), 1, 5)]
p8 <- ggplot(lg, aes(Cell, src, fill = cls)) +
  geom_tile(colour = "white", linewidth = 0.7) +
  geom_text(aes(label = abbr), size = 2.15, colour = "white") +
  facet_grid(Gene ~ ., switch = "y") +
  scale_cls(show = FALSE) +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL,
       title = "Two-sided chromatin annotation of the 8 panel loci",
       subtitle = "each gene block: outcome lead SNP (lower row) vs exposure cis lead SNP (upper row) across 8 immune tracks") +
  theme_aging(grid = "none", base_size = BASE) +
  theme(axis.text.x.top = element_text(size = 6.2, angle = 45, hjust = 0),
        axis.text.y = element_text(size = 6.4),
        strip.text.y.left = element_text(size = 6.6, angle = 0, hjust = 1),
        strip.background = element_blank(),
        strip.placement = "outside",
        axis.line = element_blank(), axis.ticks = element_blank(),
        legend.key.size = unit(11, "pt"),
        legend.text = element_text(size = 6.8),
        plot.title = element_text(size = 13, face = "bold"),
        plot.subtitle = element_text(size = 6.8),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
lg_cls <- legend_block()
p1o <- p1 | lg_cls
p2o <- p2 | lg_cls
p4o <- p4 | lg_cls
p6o <- p6 | lg_cls
p8o <- p8 | lg_cls

PANELS <- list(
  P1_exposure_state_heatmap = list(p = p1o, w = 8.6, h = 4.6),
  P2_outcome_state_heatmap  = list(p = p2o, w = 8.6, h = 4.6),
  P3_active_both_sides      = list(p = p3,  w = 6.4, h = 4.6),
  P4_class_composition      = list(p = p4o, w = 9.0, h = 4.6),
  P5_enhancer_hits          = list(p = p5,  w = 7.8, h = 5.6),
  P6_active_by_celltype     = list(p = p6o, w = 9.4, h = 4.4),
  P7_concordance_4way       = list(p = p7,  w = 6.6, h = 4.6),
  P8_twosided_stack         = list(p = p8o, w = 8.4, h = 8.8)
)

STEM <- "Fig3L3"
cat("\n=== writing to project root:", OUTD, "===\n")
allf <- character(0)
for (nm in names(PANELS)) {
  cfg <- PANELS[[nm]]
  f <- save_split(cfg$p, paste0(STEM, "_", nm), width = cfg$w, height = cfg$h)
  allf <- c(allf, f)
  cat(sprintf("  [OK] %-28s %4.1f x %4.1f in\n", nm, cfg$w, cfg$h))
}
cat("status message", length(allf), "status message")
for (x in allf) cat("   ", x, "\n")

# ------------------------------------------------------------
# ------------------------------------------------------------
summ <- merge(
  exp_best[, .(n_exp_active = sum(is_active),
               n_exp_enh    = sum(cls == "Enhancer"),
               n_exp_prom   = sum(cls == "Promoter")), by = gene],
  out_best[, .(n_out_active = sum(is_active),
               n_out_enh    = sum(cls == "Enhancer"),
               n_out_prom   = sum(cls == "Promoter")), by = gene],
  by = "gene", all = TRUE)
summ <- merge(summ,
              dc[, .(n_both      = sum(cat4 == "both active"),
                     n_exp_only  = sum(cat4 == "exposure only"),
                     n_out_only  = sum(cat4 == "outcome only"),
                     n_neither   = sum(cat4 == "neither")), by = gene],
              by = "gene", all = TRUE)
stopifnot(nrow(summ) == length(unique(exp_best$gene)))
summ <- summ[order(match(gene, gord))]
fwrite(summ, file.path(DIR, "L3_twosided_summary.csv"))
cat("status message", nrow(summ), "status message")
print(summ)
