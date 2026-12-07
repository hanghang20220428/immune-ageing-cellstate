# 04_L2_panels.R
# Figure 3 and Figure S2 panels: two-tier colocalization heatmap, hypothesis
# structure, prior-sensitivity ladder, evidence funnel, direction concordance,
# single-cell vs bulk overlap, coloc source comparison, per-gene evidence stack.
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

# ------------------------------------------------------------
# ------------------------------------------------------------
cis  <- fread(file.path(DIR, "2.16panel_cis_coloc_summary.csv"))
arr  <- fread(file.path(DIR, "L2_gene_panel_ARR_final.csv"))
all8 <- fread(file.path(DIR, "L2_gene_panel_all.csv"))
venn <- fread(file.path(DIR, "L2_sc_vs_bulk_venn.csv"))
cgm  <- fread(file.path(DIR, "L2_coloc_cellgene_matrix.csv"))
disc <- fread(file.path(DIR, "L2_discovery_stats.csv"))
l1m  <- fread(file.path(DIR, "L1_cellxgene_causal_matrix.csv"))

PANEL8 <- arr$Gene
L1GENES <- unique(l1m$Gene)
cat("[1] reading: cis", nrow(cis), "| ARR panel", length(PANEL8),
    "| venn", nrow(venn), "| cellgene", nrow(cgm), "\n")

all8_clean <- all8[!is.na(Gene) & Gene %in% L1GENES]
cat("status message", nrow(all8), "->", nrow(all8_clean),
    "status message", nrow(all8) - nrow(all8_clean), "status message")

TRAIT_COL   <- c(TL = "#8A7294", DM = "#81AAC4", FI = "#9A9A9A")
LINEAGE_COL <- c(CD4_T = "#709196", CD8_T = "#8A7294", T_other = "#A8927E",
                 NK = "#81AAC4", B = "#86BA90", Mono = "#E9D283",
                 DC = "#90BFCC", Other = "#9A9A9A")
STATUS_COL <- c(no_outcome_signal_in_window        = "#BEBEC4",
                not_colocalized_independent_signals = "#CA7578",
                source_discordant                   = "#E9D283",
                suggestive_both_sources             = "#81AAC4")
STATUS_LAB <- c(no_outcome_signal_in_window        = "H1 : no outcome signal",
                not_colocalized_independent_signals = "H3 : distinct signals",
                source_discordant                   = "source discordant",
                suggestive_both_sources             = "suggestive (both sources)")
GENE_COL8 <- c(TXN = "#8C8BA0", CAPN15 = "#709196", PLOD1 = "#81AAC4", BACH2 = "#A98C9E",
               NFKB1 = "#86BA90", HIVEP3 = "#C99679", SYNE2 = "#8A7294",
               `HLA-DRB5` = "#CA7578")
BASE <- 9; YTXT <- 8

gord <- cis[order(-H4_TenK10K_max, gene)]$gene

# ------------------------------------------------------------
# ------------------------------------------------------------
h <- cis[, .(gene,
   `GTEx\n190`       = H4_GTEx_100kb_190,
   `eQTLGen\n190`    = H4_eQTLGen_100kb_190,
   `GTEx\n191`       = H4_GTEx_100kb_191,
   `eQTLGen\n191`    = H4_eQTLGen_100kb_191,
   `TenK10K\nmax`    = H4_TenK10K_max)]
hl <- melt(h, id.vars = "gene", variable.name = "src", value.name = "H4")
hl <- hl[!is.na(H4)]
hl[, src  := factor(src, levels = c("GTEx\n190","eQTLGen\n190",
                                    "GTEx\n191","eQTLGen\n191","TenK10K\nmax"))]
hl[, gene := factor(gene, levels = rev(gord))]
p1 <- ggplot(hl, aes(src, gene)) +
  geom_tile(aes(fill = H4), colour = "white", linewidth = 0.6) +
  geom_text(aes(label = ifelse(H4 >= 0.8, sprintf("%.2f", H4),
                               ifelse(H4 >= 0.5, sprintf("%.2f", H4), ""))),
            size = 2.2, colour = ifelse(hl$H4 >= 0.5, "white", "transparent")) +
  scale_fill_gradientn(colours = c("#F9F8FB", "#DDD5E0", "#B6A5BD", "#9A83A4", "#5E4C68"),
                       name = "PP.H4", limits = c(0, 1),
                       breaks = c(0, 0.25, 0.5, 0.75, 1)) +
  scale_x_discrete(position = "top") +
  geom_vline(xintercept = 4.5, colour = NEUTRAL[["axis"]], linewidth = 0.7, linetype = "22") +
  labs(x = NULL, y = NULL,
       title = "Regional two-tier colocalization score (cis window, +/- 100 kb)",
       subtitle = paste0("left of dashed line = bulk sources (regional PP.H4, 2 outcomes)  |  ",
                         "right = TenK10K single-cell layer  |  blank = source not available")) +
  theme_aging(grid = "none", base_size = BASE) +
  theme(axis.text.x.top = element_text(size = 7.6, lineheight = 0.9),
        axis.text.y = element_text(size = YTXT),
        axis.line = element_blank(), axis.ticks = element_blank(),
        legend.key.size = unit(11, "pt"),
        plot.title = element_text(size = 13, face = "bold"),
        plot.subtitle = element_text(size = 7.2),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
n_mr    <- length(L1GENES)                        # 18
n_coloc <- length(PANEL8)                         # 8
n_strong<- sum(arr$total_score >= 4)              # 7 (grid score)
n_1e5rob<- sum(cis$p12_robust_sources != "none")  # 0
fun <- data.table(
  step = factor(c("MR-FDR\n(Layer 1)", "coloc\n(panel 8)",
                  "grid >= 4\n(cell grid)", "region\nrobust"),
                levels = c("MR-FDR\n(Layer 1)", "coloc\n(panel 8)",
                           "grid >= 4\n(cell grid)", "region\nrobust")),
  n = c(n_mr, n_coloc, n_strong, n_1e5rob))
fun[, lab := as.character(n)]
p2 <- ggplot(fun, aes(step, n)) +
  geom_col(aes(fill = step), width = 0.66) +
  geom_text(aes(label = lab), vjust = -0.45, size = 4.2,
            colour = NEUTRAL[["ink"]], fontface = "bold") +
  annotate("text", x = 4.45, y = 2.9, label = "0 genes survive\na stricter prior",
           size = 2.3, colour = NEUTRAL[["grey6"]], lineheight = 0.9,
           vjust = 0, hjust = 1) +
  scale_fill_manual(values = c("#709196", "#8A7294", "#81AAC4", "#BEBEC4"), guide = "none") +
  scale_y_continuous(limits = c(0, 22), breaks = c(0, 5, 10, 15, 20),
                     expand = expansion(mult = c(0, 0.10))) +
  labs(x = NULL, y = "Number of genes",
       title = "Regional funnel: MR and coloc",
       subtitle = paste0("each step is a stricter requirement on the same gene set\n",
                         "last bar counts genes with a region-robust source")) +
  theme_aging(grid = "y", base_size = BASE) +
  theme(axis.text.x = element_text(size = 7.2, lineheight = 0.9),
        plot.title = element_text(size = 13, face = "bold"),
        plot.subtitle = element_text(size = 7.6),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
vd <- venn[, .(gene, bulk_eQTLGen, sc_TenK10K)]
vd[, grp := ifelse(bulk_eQTLGen & sc_TenK10K, "both",
             ifelse(bulk_eQTLGen, "bulk only", "sc only"))]
vd[, grp := factor(grp, levels = c("both", "bulk only", "sc only"))]
cnt3 <- vd[, .N, by = grp]
p3 <- ggplot(cnt3, aes(grp, N)) +
  geom_col(aes(fill = grp), width = 0.62) +
  geom_text(aes(label = sprintf("%d\n(%.1f%%)", N, 100*N/nrow(vd))),
            vjust = -0.25, size = 3.2, colour = NEUTRAL[["ink"]], lineheight = 0.9) +
  scale_fill_manual(values = c(`both` = "#8A7294", `bulk only` = "#BEBEC4",
                               `sc only` = "#86BA90"), guide = "none") +
  scale_y_continuous(limits = c(0, 92), breaks = c(0, 25, 50, 75),
                     expand = expansion(mult = c(0, 0.14))) +
  labs(x = NULL, y = "Number of genes",
       title = "Single-cell vs bulk eQTL discovery overlap",
       subtitle = NULL) +
  theme_aging(grid = "y", base_size = BASE) +
  theme(axis.text.x = element_text(size = 8.4),
        plot.title = element_text(size = 8, face = "bold"),
        plot.subtitle = element_text(size = 6.8),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
st <- cis[, .(gene, H1 = pmax(fifelse(is.na(H1_GTEx_100kb_190), 0, H1_GTEx_100kb_190),
                              fifelse(is.na(H1_eQTLGen_100kb_190), 0, H1_eQTLGen_100kb_190),
                              na.rm = TRUE),
                H3 = pmax(fifelse(is.na(H3_GTEx_100kb_190), 0, H3_GTEx_100kb_190),
                          fifelse(is.na(H3_eQTLGen_100kb_190), 0, H3_eQTLGen_100kb_190),
                          na.rm = TRUE),
                H4 = pmax(fifelse(is.na(H4_GTEx_100kb_190), 0, H4_GTEx_100kb_190),
                          fifelse(is.na(H4_eQTLGen_100kb_190), 0, H4_eQTLGen_100kb_190),
                          na.rm = TRUE),
                status = coloc_status_v2)]
sl <- melt(st, id.vars = c("gene", "status"), variable.name = "hyp", value.name = "PP")
sl[, hyp := factor(hyp, levels = c("H4", "H1", "H3"))]
sl[, gene := factor(gene, levels = rev(gord))]
p4 <- ggplot(sl, aes(hyp, gene)) +
  geom_tile(aes(fill = PP), colour = "white", linewidth = 0.6) +
  geom_text(aes(label = ifelse(PP >= 0.5, sprintf("%.2f", PP), "")),
            size = 2.3, colour = "white") +
  geom_point(data = unique(sl[, .(gene, status)]),
             aes(x = 3.72, y = gene, colour = status), size = 2.2, inherit.aes = FALSE) +
  scale_fill_gradientn(colours = c("#F9F8FB", "#DDD5E0", "#B6A5BD", "#9A83A4", "#5E4C68"),
                       name = "Posterior", limits = c(0, 1),
                       breaks = c(0, 0.5, 1)) +
  scale_colour_manual(values = STATUS_COL, labels = STATUS_LAB, name = "Verdict") +
  scale_x_discrete(position = "top", expand = expansion(add = c(0.55, 1.15))) +
  labs(x = NULL, y = NULL,
       title = "Regional hypothesis structure",
       subtitle = paste0("H4 = shared / H1 = eQTL only / H3 = two signals\n",
                         "best bulk source; TL outcome  |  dot = verdict")) +
  theme_aging(grid = "none", base_size = BASE) +
  theme(axis.text.x.top = element_text(size = 8.4),
        axis.text.y = element_text(size = YTXT),
        axis.line = element_blank(), axis.ticks = element_blank(),
        legend.key.size = unit(10, "pt"),
        legend.text = element_text(size = 6.6), legend.title = element_text(size = 7.2),
        plot.title = element_text(size = 13, face = "bold"),
        plot.subtitle = element_text(size = 6.6),
        plot.margin = margin(4, 22, 4, 4))

# ------------------------------------------------------------
#
#      （CAPN15/MAPKAPK3/NFKB1/SYNE2/HLA-DRB5/PLOD1 = 1.98~2.00）
# ------------------------------------------------------------
p12 <- fread(file.path(DIR, "2.16panel_cis_coloc_p12_sensitivity.csv"))
p12 <- p12[outcome == "GCST90840190" & source %in% c("GTEx_WB", "eQTLGen")]
p12 <- p12[, .SD[which.max(PP.H4)], by = .(gene, source, p12)]
p12[, src_lab := fifelse(source == "GTEx_WB", "GTEx Whole_Blood", "eQTLGen")]
p12[, st := cis$coloc_status_v2[match(gene, cis$gene)]]
p12[, p12f := factor(p12, levels = c(1e-4, 1e-5, 1e-6),
                     labels = c("1e-4
(nominal)", "1e-5", "1e-6
(strictest)"))]
p12[, series := paste0(gene, " : ", fifelse(source == "GTEx_WB", "GTEx", "eQTLGen"))]
sord <- p12[get("p12") == 1e-4][order(PP.H4), series]
p12[, series := factor(series, levels = sord)]
H4_HI <- 0.80
p5 <- ggplot(p12, aes(p12f, pmax(PP.H4, 1e-30), group = series)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = H4_HI, ymax = Inf,
           fill = "#8A7294", alpha = 0.07) +
  geom_hline(yintercept = H4_HI, colour = "#8A7294",
             linewidth = 0.45, linetype = "22") +
  geom_line(alpha = 0.55, linewidth = 0.55, colour = NEUTRAL[["grey6"]]) +
  geom_point(aes(fill = st), shape = 21, size = 2.7, stroke = 0.8, colour = "white") +
  annotate("text", x = 3.45, y = 0.95, label = "PP.H4 = 0.80 threshold", size = 2.2,
           colour = NEUTRAL[["grey5"]], hjust = 1, vjust = 0, lineheight = 0.9) +
  scale_fill_manual(values = STATUS_COL, labels = STATUS_LAB, name = "Verdict") +
  scale_x_discrete(expand = expansion(add = 0.45)) +
  scale_y_log10(limits = c(1e-27, 3), breaks = 10^c(-24, -18, -12, -6, -2, 0),
                labels = c("10^-24", "10^-18", "10^-12",
                           "10^-6", "10^-2", "1"),
                expand = expansion(mult = c(0.04, 0.06))) +
  labs(x = "coloc prior on a shared causal variant (p12)",
       y = "PP.H4  (log scale)",
       title = "Does regional PP.H4 survive?",
       subtitle = "one line per gene x source; none survives the strictest p12") +
  theme_aging(grid = "y", base_size = BASE) +
  theme(axis.text.x = element_text(size = 6.8, lineheight = 0.9),
        legend.key.size = unit(10, "pt"),
        legend.text = element_text(size = 6.6), legend.title = element_text(size = 7.2),
        plot.title = element_text(size = 13, face = "bold"),
        plot.subtitle = element_text(size = 7.2),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
d6 <- cis[, .(gene, dir_agree_frac = as.numeric(dir_agree_frac),
              outcome_p = as.numeric(outcome_p_min_190),
              status = coloc_status_v2,
              n_cell = n_celltype_H4_ge080)]
d6[, nlp := -log10(pmax(outcome_p, 1e-300))]
d6[, gene := factor(gene, levels = rev(gord))]
p6 <- ggplot(d6, aes(dir_agree_frac, gene)) +
  geom_col(aes(fill = status), width = 0.66) +
  geom_text(aes(label = sprintf("%.0f%%", 100*dir_agree_frac)),
            hjust = -0.18, size = 2.8, colour = NEUTRAL[["ink"]]) +
  scale_fill_manual(values = STATUS_COL, labels = STATUS_LAB, name = "Verdict") +
  scale_x_continuous(limits = c(0, 1.30), breaks = c(0, 0.5, 1),
                     labels = c("0", "50%", "100%")) +
  labs(x = "Concordant direction, fraction of cell types", y = NULL,
       title = "Direction concordance",
       subtitle = paste0("coloc ABF is sign-blind; direction reported separately\n",
                         "verdict classes = regional PP.H4")) +
  theme_aging(grid = "x", base_size = BASE) +
  theme(axis.text.y = element_text(size = YTXT), axis.line.y = element_blank(),
        axis.ticks.y = element_blank(), legend.key.size = unit(10, "pt"),
        legend.text = element_text(size = 6.6), legend.title = element_text(size = 7.2),
        plot.title = element_text(size = 8, face = "bold"),
        plot.subtitle = element_text(size = 7.6),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
cg <- cgm[Gene %in% PANEL8]
cg[, maxH4 := pmax(TL, DM, FI, na.rm = TRUE)]
cmpsum <- cg[, .(n_tested = .N, n_ge080 = sum(maxH4 >= 0.8),
                 n_ge099 = sum(maxH4 >= 0.99),
                 med = median(maxH4), minv = min(maxH4)), by = Gene]

cis_sum <- cis[gene %in% PANEL8, .(Gene = gene, n_ge080_cis = n_celltype_H4_ge080,
                                   max_cis = H4_TenK10K_max)]
cmp <- merge(cmpsum, cis_sum, by = "Gene", all.x = TRUE)
cmp[is.na(n_ge080_cis), n_ge080_cis := 0]
cmp[, Gene := factor(Gene, levels = rev(gord[gord %in% PANEL8]))]
cl <- melt(cmp, id.vars = "Gene",
           measure.vars = c("n_ge080", "n_ge080_cis"),
           variable.name = "src", value.name = "n")
cl[, src := factor(src, levels = c("n_ge080_cis", "n_ge080"),
                   labels = c("cis rerun",
                              "original matrix"))]
p7 <- ggplot(cl, aes(n, Gene)) +
  geom_col(aes(fill = src), width = 0.66, orientation = "y",
           position = position_dodge(width = 0.72)) +
  geom_text(aes(label = n), hjust = -0.28, size = 2.6,
            colour = NEUTRAL[["ink"]], position = position_dodge(width = 0.72)) +
  scale_fill_manual(values = c(`cis rerun` = "#81AAC4",
                               `original matrix` = "#BEBEC4"),
                    name = "Colocalization run") +
  scale_x_continuous(limits = c(0, 32), breaks = c(0, 10, 20, 30),
                     expand = expansion(mult = c(0, 0.06))) +
  labs(x = "Cell types with PP.H4 >= 0.80", y = NULL,
       title = "Cell-type colocalization: original matrix vs cis rerun") +
  theme_aging(grid = "x", base_size = BASE) +
  theme(axis.text.y = element_text(size = YTXT), axis.line.y = element_blank(),
        axis.ticks.y = element_blank(), legend.key.size = unit(11, "pt"),
        legend.position = "right",
        plot.title = element_text(size = 8, face = "bold"),
        plot.subtitle = element_text(size = 7.0, lineheight = 1.15),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
cis8 <- cis[gene %in% PANEL8]
ev <- data.table(gene = rev(gord[gord %in% PANEL8]))
ev <- merge(ev, arr[, .(gene = Gene, score = total_score, n_mr = n_mr_cells,
                        n_cellcoloc = n_coloc_cells_TenK10K)], by = "gene", all.x = TRUE)
ev <- merge(ev, cis8[, .(gene, dir = as.numeric(dir_agree_frac),
                         status = coloc_status_v2,
                         n_cell_h4 = n_celltype_H4_ge080,
                         p12 = p12_robust_sources)], by = "gene", all.x = TRUE)
ev[, drug := c(TXN = 3, CAPN15 = 0, PLOD1 = 1, BACH2 = 0,
               NFKB1 = 5, HIVEP3 = 0, SYNE2 = 0, `HLA-DRB5` = 0)[gene]]
ev[, p12_robust := fifelse(is.na(p12) | p12 == "none", 0, 1)]
ev[, gene := factor(gene, levels = rev(gord[gord %in% PANEL8]))]

NUMLAYERS <- c("score", "n_mr", "n_cellcoloc", "dir", "drug", "p12_robust")
for (cc in NUMLAYERS) ev[[cc]] <- as.numeric(ev[[cc]])
evl <- melt(ev, id.vars = "gene", measure.vars = NUMLAYERS,
            variable.name = "layer", value.name = "val")
stopifnot(is.numeric(evl$val))
evl <- merge(evl, ev[, .(gene, n_cell_h4)], by = "gene", all.x = TRUE)
evl[, layer := factor(layer,
  levels = c("score", "n_mr", "n_cellcoloc", "dir", "drug", "p12_robust"),
  labels = c("Coloc\n(0-4)", "MR\n(cells)", "Coloc\n(cells)",
             "Dir.\n(%)", "Drugs\n(bank)", "P12"))]
norm01 <- function(x) { r <- range(x, na.rm = TRUE)
  if (!is.finite(diff(r)) || diff(r) == 0) return(rep(0.5, length(x)))
  (x - r[1]) / diff(r) }
evl[, z := norm01(val), by = layer]
wgt <- function(n) { if (is.na(n)) return(0); min(1, n / 10) }
evl[, is_na := is.na(val)]
evl[, lbl := fcase(
  is_na, "n/a",
  grepl("^Dir", layer), sprintf("%.0f%%", 100 * val),
  grepl("^P12", layer), fifelse(val >= 1, "yes", "-"),
  default = sprintf("%.0f", val))]
evl[, txt_col := fifelse(is_na, NEUTRAL[["grey6"]],
                         fifelse(z >= 0.45 | !is.finite(z), "white", NEUTRAL[["ink"]]))]
cat("status message", nrow(evl), "status message", sum(evl$is_na), "\n")

p8 <- ggplot(evl, aes(layer, gene)) +
  geom_tile(data = evl[is_na == TRUE], fill = "#E4E4EA",
            colour = "white", linewidth = 0.6) +
  geom_tile(data = evl[is_na == FALSE], aes(fill = z),
            colour = "white", linewidth = 0.6) +
  geom_text(aes(label = lbl, colour = txt_col), size = 2.4) +
  scale_colour_identity() +
  scale_fill_gradientn(colours = c("#F9F8FB", "#DDD5E0", "#B6A5BD", "#8A7294"),
                       name = "within-column\nscaled value", limits = c(0, 1),
                       breaks = c(0, 1), na.value = "#E4E4EA") +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL,
       title = "Per-gene evidence stack") +
  theme_aging(grid = "none", base_size = BASE) +
  theme(axis.text.x.top = element_text(size = 6.2, lineheight = 0.85),
        axis.text.y = element_text(size = YTXT),
        axis.line = element_blank(), axis.ticks = element_blank(),
        legend.key.size = unit(10, "pt"),
        plot.title = element_text(size = 8, face = "bold"),
        plot.subtitle = element_text(size = 7.2),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
PANELS <- list(
  P1_coloc_two_tier_heatmap = list(p = p1, w = 7.0,  h = 4.6),
  P2_evidence_funnel        = list(p = p2, w = 5.4,  h = 5.0),
  P3_sc_vs_bulk_overlap     = list(p = p3, w = 3.46, h = 2.09),
  P4_hypothesis_structure   = list(p = p4, w = 6.2,  h = 4.6),
  P5_p12_sensitivity        = list(p = p5, w = 6.6,  h = 5.4),
  P6_direction_concordance  = list(p = p6, w = 3.46, h = 2.65),
  P7_celltype_coloc_vs_cis  = list(p = p7, w = 3.46, h = 2.03),
  P8_evidence_stack         = list(p = p8, w = 3.46, h = 1.99)
)

STEM <- "Fig2L2"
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
