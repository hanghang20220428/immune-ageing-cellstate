# 02_L1_panels.R
# Figure 2 panels: Layer-1 heatmap, lineage yield, per-gene breadth, pairs per
# cell type, MR robustness, specificity and directional pleiotropy.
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

OUTD  <- "C:/aging_proj"
DIR   <- "C:/aging_proj/5.0results"

# ------------------------------------------------------------
# ------------------------------------------------------------
m   <- fread(file.path(DIR, "L1_cellxgene_causal_matrix.csv"))
cnt <- fread(file.path(DIR, "L1_gene_celltype_count.csv"))
ent <- fread(file.path(DIR, "L2_entropy_scores.csv"))
rob <- fread(file.path(DIR, "P0_MR_robustness_summary.csv"))
ple <- fread(file.path(DIR, "P0_cell_pleiotropy.csv"))
clc <- fread(file.path(DIR, "L2_coloc_two_tier_score.csv"))

stopifnot(nrow(m) %in% c(59, 60))
stopifnot(all(m$FI == 0))
cat("[1] reading:", nrow(m), "status message", length(unique(m$Gene)), "genes /",
    length(unique(m$CellType)), "cell types\n")

# ------------------------------------------------------------
# ------------------------------------------------------------
for (cc in c("TL", "DM", "FI")) m[[cc]] <- as.numeric(m[[cc]])
lg <- melt(m, id.vars = c("CellType", "Gene"),
           measure.vars = c("TL", "DM", "FI"),
           variable.name = "Trait", value.name = "beta")
lg <- lg[beta != 0]
lg[, Trait := factor(Trait, levels = c("TL", "DM", "FI"))]
lg[, dir := ifelse(beta > 0, "up", "down")]
cat("status message", nrow(lg), " (TL", sum(lg$Trait == "TL"),
    "/ DM", sum(lg$Trait == "DM"), "/ FI", sum(lg$Trait == "FI"), ")\n")

gord <- cnt[order(-total_cell_hits,
                  ent$entropy[match(Gene, ent$Gene)], Gene)]$Gene
lg[, Gene := factor(Gene, levels = rev(gord))]

lin_of <- function(ct) {
  if (grepl("^CD4", ct))                                  "CD4_T"
  else if (grepl("^CD8", ct))                             "CD8_T"
  else if (grepl("^(dnT|gdT|MAIT|Treg|Tregs)", ct))       "T_other"
  else if (grepl("^(cDC|pDC|DC|mDC)", ct))                "DC"
  else if (grepl("^NK", ct))                              "NK"
  else if (grepl("^B", ct))                               "B"
  else if (grepl("Mono", ct))                             "Mono"
  else "Other"
}
lg[, lineage := vapply(CellType, lin_of, character(1))]
cell_hits <- lg[, .N, by = .(CellType, lineage)]
setorder(cell_hits, lineage, -N)
cord <- cell_hits$CellType
lg[, CellType := factor(CellType, levels = cord)]
cell_hits[, CellType := factor(CellType, levels = cord)]
cat("[3] cell types:", length(cord), "| lineage:",
    paste(names(table(lg$lineage)), table(lg$lineage), sep = "=", collapse = " "), "\n")

TRAIT_COL   <- c(TL = "#8A7294", DM = "#81AAC4", FI = "#9A9A9A")
LINEAGE_COL <- c(CD4_T = "#709196", CD8_T = "#8A7294", T_other = "#A8927E",
                 NK = "#81AAC4", B = "#86BA90", Mono = "#E9D283",
                 DC = "#90BFCC", Other = "#9A9A9A")
BASE <- 9
YTXT <- 8

SUB  <- "TenK10K sc-eQTL -> TL / FI / DM  |  60 cell x gene causal pairs  |  18 MR-FDR genes"

# ------------------------------------------------------------
# ------------------------------------------------------------
lg[, lbl := ifelse(dir == "up", "+", "-")]
p1 <- ggplot(lg, aes(CellType, Gene)) +
  geom_tile(aes(fill = Trait), colour = "white", linewidth = 0.5) +
  geom_text(aes(label = lbl), size = 2.6, colour = "white", fontface = "bold") +
  scale_fill_manual(values = TRAIT_COL, name = "Trait") +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL,
       title = "Cell-type-specific causal pairs",
       subtitle = paste0(SUB, "  |  sign = effect direction (+ up / - down)")) +
  theme_aging(grid = "none", base_size = BASE) +
  theme(axis.text.x.top = element_text(angle = 90, hjust = 0, vjust = 0.5, size = 7.6),
        axis.text.y     = element_text(size = YTXT),
        axis.line = element_blank(), axis.ticks = element_blank(),
        legend.position = "right", legend.key.size = unit(11, "pt"),
        plot.title = element_text(size = 13, face = "bold"),
        plot.subtitle = element_text(size = 7.6),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
gb <- lg[, .(TL = sum(Trait == "TL"), DM = sum(Trait == "DM")), by = Gene]
gb <- melt(gb, id.vars = "Gene", variable.name = "Trait", value.name = "n")
gb[, Trait := factor(Trait, levels = c("TL", "DM"))]
gb[, Gene  := factor(Gene,  levels = rev(gord))]
p2 <- ggplot(gb, aes(n, Gene)) +
  geom_col(aes(fill = Trait), width = 0.68, orientation = "y") +
  scale_fill_manual(values = TRAIT_COL, name = "Trait") +
  scale_x_continuous(breaks = c(0, 2, 4, 6, 8, 10),
                     expand = expansion(mult = c(0, 0.16))) +
  labs(x = "Number of cell types", y = NULL,
       title = "Cell-type breadth per gene",
       subtitle = "stacked by outcome trait") +
  theme_aging(grid = "x", base_size = BASE) +
  theme(axis.text.y = element_text(size = YTXT), axis.line.y = element_blank(),
        axis.ticks.y = element_blank(), legend.key.size = unit(11, "pt"),
        plot.title = element_text(size = 13, face = "bold"),
        plot.subtitle = element_text(size = 7.6),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
ent2 <- ent[Gene %in% gord][, .(Gene, entropy)]
ent2[, Gene := factor(Gene, levels = rev(gord))]
p3 <- ggplot(ent2, aes(entropy, Gene)) +
  geom_segment(aes(x = 0.60, xend = entropy, yend = Gene),
               colour = NEUTRAL[["grey5"]], linewidth = 0.5) +
  geom_point(size = 2.0, colour = "#8A7294") +
  scale_x_continuous(limits = c(0.60, 1.0), breaks = c(0.6, 0.7, 0.8, 0.9, 1.0)) +
  labs(x = "Cell-type entropy  (low = specific)", y = NULL,
       title = "Cell-type specificity per gene",
       subtitle = "entropy across the 21 cell types") +
  theme_aging(grid = "x", base_size = BASE) +
  theme(axis.text.y = element_text(size = YTXT), axis.line.y = element_blank(),
        axis.ticks.y = element_blank(),
        plot.title = element_text(size = 13, face = "bold"),
        plot.subtitle = element_text(size = 7.6),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
cb <- lg[, .N, by = .(CellType, Trait)]
cb[, CellType := factor(CellType, levels = cord)]
p4 <- ggplot(cb, aes(N, CellType)) +
  geom_col(aes(fill = Trait), width = 0.68, orientation = "y") +
  scale_fill_manual(values = TRAIT_COL, name = "Trait") +
  scale_x_continuous(breaks = c(0, 2, 4, 6), expand = expansion(mult = c(0, 0.16))) +
  labs(x = "Number of causal gene pairs", y = NULL,
       title = "Causal pairs per cell type",
       subtitle = "stacked by outcome trait") +
  theme_aging(grid = "x", base_size = BASE) +
  theme(axis.text.y = element_text(size = YTXT), axis.line.y = element_blank(),
        axis.ticks.y = element_blank(), legend.key.size = unit(11, "pt"),
        plot.title = element_text(size = 13, face = "bold"),
        plot.subtitle = element_text(size = 7.6),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
db <- data.table(Trait = factor(c("TL", "DM", "FI"), levels = c("TL", "DM", "FI")),
                 N = c(sum(lg$Trait == "TL"), sum(lg$Trait == "DM"), 0))
p5 <- ggplot(db, aes(Trait, N)) +
  geom_col(aes(fill = Trait), width = 0.60) +
  geom_text(aes(label = N), vjust = -0.5, size = 3.6, colour = NEUTRAL[["ink"]]) +
  scale_fill_manual(values = TRAIT_COL, guide = "none") +
  scale_y_continuous(breaks = c(0, 10, 20, 30, 40),
                     expand = expansion(mult = c(0, 0.18))) +
  labs(x = NULL, y = "Number of causal pairs",
       title = "Causal pairs by outcome trait",
       subtitle = "FI (frailty index) yields 0 pairs : all null") +
  theme_aging(grid = "y", base_size = BASE) +
  theme(plot.title = element_text(size = 13, face = "bold"),
        plot.subtitle = element_text(size = 7.6),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
r2 <- rob[Gene %in% gord, .(Gene,
        IVW   = -log10(pmax(ivw_p,   1e-300)),
        WM    = -log10(pmax(wmed_p,  1e-300)),
        Egger = -log10(pmax(egger_p, 1e-300)))]
r2 <- melt(r2, id.vars = "Gene", variable.name = "Method", value.name = "nlp")
r2[, Method := factor(Method, levels = c("IVW", "WM", "Egger"))]
r2[, Gene := factor(Gene, levels = rev(gord))]
FLOOR <- -log10(0.05)
lab_rob <- unique(rob[Gene %in% gord, .(Gene, MR_robust)])
p6 <- ggplot(r2, aes(Method, Gene)) +
  geom_tile(aes(fill = nlp), colour = "white", linewidth = 0.5) +
  geom_text(aes(label = ifelse(nlp >= FLOOR, "*", "")), size = 4.0,
            colour = "white", vjust = 0.8) +
  scale_fill_gradientn(colours = c("#F7F5F8", "#DDD5E0", "#B6A5BD", "#8A7294"),
                       name = "log10 p", limits = c(0, NA)) +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL,
       title = "MR method robustness",
       subtitle = "* p < 0.05  |  IVW = inverse variance weighted, WM = weighted median") +
  theme_aging(grid = "none", base_size = BASE) +
  theme(axis.text.x.top = element_text(size = 9),
        axis.text.y = element_text(size = YTXT),
        axis.line = element_blank(), axis.ticks = element_blank(),
        legend.key.size = unit(11, "pt"),
        plot.title = element_text(size = 13, face = "bold"),
        plot.subtitle = element_text(size = 7.6),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
pf <- ple[Gene %in% gord, .(Gene, up = n_pos, down = -n_neg)]
pfm <- melt(pf, id.vars = "Gene", variable.name = "dir", value.name = "n")
pfm[, Gene := factor(Gene, levels = rev(gord))]
pfm[, dir := factor(dir, levels = c("down", "up"))]
pfm <- pfm[n != 0]
p7 <- ggplot(pfm, aes(n, Gene)) +
  geom_col(aes(fill = dir), width = 0.68, orientation = "y") +
  geom_vline(xintercept = 0, colour = NEUTRAL[["axis"]], linewidth = 0.5) +
  scale_fill_manual(values = c(down = "#81AAC4", up = "#CA7578"),
                    name = "Direction", breaks = c("up", "down"),
                    labels = c("up (+) in cell type", "down (-) in cell type")) +
  scale_x_continuous(breaks = c(-8, -4, 0, 2), limits = c(-8.8, 2.6)) +
  labs(x = "Number of cell types", y = NULL,
       title = "Directional pleiotropy across cell types",
       subtitle = "genes with both + and - effects are cell-type pleiotropic") +
  theme_aging(grid = "none", base_size = BASE) +
  theme(axis.text.y = element_text(size = YTXT), axis.line.y = element_blank(),
        axis.ticks.y = element_blank(), legend.key.size = unit(11, "pt"),
        legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        plot.title = element_text(size = 13, face = "bold"),
        plot.subtitle = element_text(size = 7.6),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
drug <- data.table(Gene = c("NFKB1", "PLOD1", "TXN", "MAPKAPK3", "CAPN15"),
                   n_drug = c(5, 1, 3, 2, 0))

clc_clean <- clc[!is.na(Gene) & Gene %in% gord]
DROPPED   <- clc[is.na(Gene) | !Gene %in% gord]
cat("status message", nrow(clc), "status message", nrow(clc_clean),
    "status message", nrow(DROPPED), "status message")
cat("status message", paste(sort(clc_clean$Gene), collapse = ", "), "\n")
cat("status message", paste(head(sort(as.character(DROPPED$Gene)), 8), collapse = ", "), "...\n")

gg <- merge(data.table(Gene = gord), cnt[, .(Gene, total_cell_hits)], by = "Gene", all.x = TRUE)
gg <- merge(gg, ent[, .(Gene, entropy)], by = "Gene", all.x = TRUE)
gg <- merge(gg, clc_clean[!duplicated(Gene), .(Gene, total_score)], by = "Gene", all.x = TRUE)
gg <- merge(gg, drug, by = "Gene", all.x = TRUE)
gg[is.na(n_drug),  n_drug  := 0]
gg[is.na(total_score), total_score := NA_real_]
PANEL8 <- c("TXN", "CAPN15", "PLOD1", "BACH2", "NFKB1", "HIVEP3", "SYNE2", "HLA-DRB5")
gg[, panel := ifelse(Gene %in% PANEL8, "8-gene panel", "other")]
gg[, spec  := 1 - entropy]
gg[, score_lab := ifelse(is.na(total_score), "not assessed",
                         ifelse(total_score >= 4, "4 (dual-source)",
                                as.character(total_score)))]
cat("status message"); print(gg[, .N, by = score_lab][order(score_lab)])

p8 <- ggplot(gg, aes(spec, total_cell_hits)) +
  geom_point(aes(size = n_drug, colour = score_lab, shape = panel),
             alpha = 0.92, stroke = 1.1) +
  geom_text(aes(label = Gene), size = 2.6, vjust = -1.7,
            colour = NEUTRAL[["ink"]], check_overlap = TRUE) +
  scale_size_continuous(range = c(2.0, 7.0), name = "Drugs\n(DrugBank / DrugReflector)",
                        breaks = c(0, 1, 2, 3, 5)) +
  scale_colour_manual(values = c(`not assessed` = "#CFCFCF",
                                 `0` = "#B4B4B4",
                                 `1` = "#8FB8D8",
                                 `4 (dual-source)` = "#8A7294"),
                      name = "Coloc score", drop = FALSE) +
  scale_shape_manual(values = c(`8-gene panel` = 16, other = 1), name = NULL) +
  scale_x_continuous(limits = c(0.0, 0.45), breaks = c(0, 0.1, 0.2, 0.3, 0.4)) +
  scale_y_continuous(breaks = c(0, 3, 6, 9), expand = expansion(mult = c(0.14, 0.22))) +
  labs(x = "Cell-type specificity  (1 - entropy)", y = "Cell-type breadth",
       title = "Breadth vs specificity of causal genes",
       subtitle = "size = druggable compounds  |  fill = two-tier coloc score") +
  theme_aging(grid = "both", base_size = BASE) +
  theme(legend.key.size = unit(11, "pt"), legend.box = "vertical",
        legend.spacing = unit(1.5, "pt"),
        plot.title = element_text(size = 13, face = "bold"),
        plot.subtitle = element_text(size = 7.6),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
n_ct_of <- unique(lg[, .(CellType, lineage)])[, .(n_ct = uniqueN(CellType)), by = lineage]
pairs_of <- lg[, .(pairs = .N), by = lineage]
tl_of <- lg[Trait == "TL", .N, by = lineage]; setnames(tl_of, "N", "TL")
dm_of <- lg[Trait == "DM", .N, by = lineage]; setnames(dm_of, "N", "DM")

ct_short <- function(x) {
  x <- sub("^CD4_", "", x); x <- sub("^CD8_", "", x)
  x <- sub("^B_", "B ", x);  x <- sub("^NK_", "NK ", x)
  sub("_Mono$", " Mono", x)
}
mem_of <- cell_hits[order(lineage, -N),
                    .(members = paste(vapply(as.character(CellType), ct_short,
                                             character(1)), collapse = " / ")),
                    by = lineage]

lin_tab <- Reduce(function(a, b) merge(a, b, by = "lineage", all.x = TRUE),
                  list(n_ct_of, pairs_of, tl_of, dm_of, mem_of))
lin_tab[is.na(TL), TL := 0L]; lin_tab[is.na(DM), DM := 0L]
lin_tab[, rate := pairs / n_ct]
lin_tab[, ylab := sprintf("%s  (%d ct)\n%s", lineage, n_ct, members)]
setorder(lin_tab, -pairs, lineage)
lin_tab[, ylab := factor(ylab, levels = rev(ylab))]

lin_long <- melt(lin_tab, id.vars = c("lineage", "ylab", "pairs", "n_ct", "rate"),
                 measure.vars = c("TL", "DM"), variable.name = "Trait", value.name = "n")
lin_long[, Trait := factor(Trait, levels = c("TL", "DM"))]

cat("status message"); print(lin_tab[, .(lineage, n_ct, TL, DM, pairs, rate)])

RATE_X <- 21.2
p10 <- ggplot(lin_long, aes(n, ylab)) +
  geom_col(aes(fill = Trait), width = 0.66, orientation = "y") +
  geom_text(data = lin_tab, aes(x = pairs + 0.6, y = ylab, label = pairs),
            hjust = 0, size = 2.8, colour = NEUTRAL[["ink"]]) +
  geom_text(data = lin_tab, aes(x = RATE_X, y = ylab, label = sprintf("%.1f", rate)),
            hjust = 0, size = 2.8, colour = NEUTRAL[["grey5"]]) +
  scale_fill_manual(values = TRAIT_COL, name = "Trait") +
  scale_x_continuous(limits = c(0, 24), breaks = c(0, 5, 10, 15, 20),
                     expand = expansion(mult = c(0, 0.01))) +
  labs(x = "Number of causal gene pairs", y = NULL,
       title = "Causal yield by immune lineage",
       subtitle = paste0("T-cell lineages carry 41 of the 60 pairs (68%)",
                         "  |  right column = pairs per cell type")) +
  theme_aging(grid = "x", base_size = BASE) +
  theme(axis.text.y = element_text(size = 7.4, lineheight = 0.95),
        axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        legend.key.size = unit(11, "pt"),
        plot.title = element_text(size = 13, face = "bold"),
        plot.subtitle = element_text(size = 7.6),
        plot.margin = margin(4, 6, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
PANELS <- list(
  P1_main_heatmap        = list(p = p1, w = 11.0, h = 6.6),
  P2_breadth_per_gene    = list(p = p2, w = 4.6,  h = 6.0),
  P3_specificity_per_gene= list(p = p3, w = 4.6,  h = 6.0),
  P4_pairs_per_celltype  = list(p = p4, w = 4.6,  h = 6.0),
  P5_pairs_by_trait      = list(p = p5, w = 3.6,  h = 4.0),
  P6_MR_robustness       = list(p = p6, w = 4.4,  h = 6.0),
  P7_directional_pleio   = list(p = p7, w = 4.8,  h = 6.0),
  P8_breadth_vs_spec     = list(p = p8, w = 5.2,  h = 5.0),
  P10_lineage_yield      = list(p = p10, w = 11.0, h = 4.0)
)

STEM <- "Fig1L1"
cat("\n=== writing to project root:", OUTD, "===\n")
allf <- character(0)
for (nm in names(PANELS)) {
  cfg <- PANELS[[nm]]
  f <- save_split(cfg$p, paste0(STEM, "_", nm),
                  width = cfg$w, height = cfg$h)
  allf <- c(allf, f)
  cat(sprintf("  [OK] %-26s %4.1f x %4.1f in\n", nm, cfg$w, cfg$h))
}
cat("status message", length(allf), "status message")
for (x in allf) cat("   ", x, "\n")
