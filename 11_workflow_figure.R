# 11_workflow_figure.R
# Figure 1: the analytic workflow, drawn with base grid at 170 x 200 mm.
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
  library(data.table); library(ggplot2); library(grid)
})

IN  <- 170 / 25.4     # 170 mm -> inch
HGT <- 200 / 25.4     # 200 mm -> inch
cat(sprintf("[size] %.3f x %.3f in  (= %.0f x %.0f mm)\n", IN, HGT, IN*25.4, HGT*25.4))

# ------------------------------------------------------------
#
# ------------------------------------------------------------
# ------------------------------------------------------------
# ------------------------------------------------------------
C_DATA  <- "#709196"
C_OUT   <- "#C0A685"
C_L1    <- "#A9BBC0"
C_L2    <- "#81AAC4"
C_L3    <- "#8A7294"
C_L4    <- "#709196"
C_L5    <- "#A8927E"
C_GATE  <- "#C6977A"
C_DELIV <- "#8A7C94"
C_INK  <- NEUTRAL[["ink"]]
C_MUT  <- NEUTRAL[["mut"]]
GREY   <- NEUTRAL[["grey6"]]

C_LAYER <- c(C_L1, C_L2, C_L3, C_L4, C_L5)

SM_CAP <- 0.44
lite <- function(hex, f = 0.86) {
  r <- grDevices::col2rgb(hex)[, 1] / 255
  if (f >= 0) {
    out <- r + (1 - r) * f
    return(grDevices::rgb(out[1], out[2], out[3]))
  }
  hsv <- grDevices::rgb2hsv(r[1], r[2], r[3])
  v   <- max(0.12, hsv[3] * (1 + f))
  s   <- min(hsv[2], SM_CAP - 0.02)
  o   <- grDevices::col2rgb(grDevices::hsv(hsv[1], s, v))
  out <- c(o[1, 1], o[2, 1], o[3, 1]) / 255
  chk <- grDevices::rgb2hsv(out[1], out[2], out[3])
  if (chk[2] > SM_CAP) {
    o2  <- grDevices::col2rgb(grDevices::hsv(chk[1], SM_CAP - 0.03, chk[3]))
    out <- c(o2[1, 1], o2[2, 1], o2[3, 1]) / 255
  }
  grDevices::rgb(out[1], out[2], out[3])
}

# ============================================================
# ============================================================
Y_TITLE   <- 0.990
Y_SUBT    <- 0.970
H_IN      <- 0.076
Y_IN_TOP  <- 0.948
Y_ARR1    <- 0.874
H_L       <- 0.132
GAP_L     <- 0.022
H_L5      <- 0.150
H_OUT     <- 0.070

y_cursor <- Y_IN_TOP - H_IN - 0.008
y_L_top  <- y_cursor
y_L_bot  <- y_L_top - 4 * H_L - 3 * GAP_L
y_5_top  <- y_L_bot - 0.016
y_5_bot  <- y_5_top - H_L5
y_o_top  <- y_5_bot - 0.014
y_o_bot  <- y_o_top - H_OUT

cat(sprintf("[budget] inputs top=%.3f | L1 top=%.3f | L4 bottom=%.3f | L5 %.3f-%.3f | out %.3f-%.3f\n",
            Y_IN_TOP, y_L_top, y_L_bot, y_5_bot, y_5_top, y_o_bot, y_o_top))
stopifnot(y_o_bot > 0.004)

# ------------------------------------------------------------
# ------------------------------------------------------------
draw_workflow <- function() {
  grid.newpage()
  MX <- 0.010; W <- 1 - 2 * MX

  box <- function(xc, y, w, h, fill, border, lwd = 0.7, r = 0.010) {
    grid.roundrect(x = unit(xc, "npc"), y = unit(y, "npc"),
                   width = unit(w, "npc"), height = unit(h, "npc"),
                   r = unit(r, "npc"), gp = gpar(fill = fill, col = border, lwd = lwd))
  }
  boxL <- function(xl, y, w, h, ...) box(xl + w / 2, y, w, h, ...)
  txt <- function(x, y, lab, size = 6.0, col = C_INK, face = 1, just = "left") {
    grid.text(lab, x = unit(x, "npc"), y = unit(y, "npc"), just = just,
              gp = gpar(fontsize = size, col = col, fontface = face, fontfamily = "Arial"))
  }
  arr <- function(x, y0, y1) {
    grid.lines(x = unit(c(x, x), "npc"), y = unit(c(y0, y1), "npc"),
               gp = gpar(col = GREY, lwd = 0.8),
               arrow = grid::arrow(type = "closed", length = unit(1.5, "mm")))
  }

  txt(MX, Y_TITLE,
      "Cell-type-specific causal gene discovery for telomere length",
      size = 13.0, face = 2)
  txt(MX, Y_SUBT,
      "TenK10K single-cell eQTL across 28 immune cell types and four ageing outcomes; five nested evidence layers",
      size = 7.6, col = C_MUT)

  wIn <- (W - 0.012) / 2
  yIn <- Y_IN_TOP - H_IN / 2
  boxL(MX, yIn, wIn, H_IN, lite(C_DATA, 0.84), C_DATA, lwd = 0.9)
  txt(MX + 0.012, Y_IN_TOP - 0.019, "EXPOSURE   TenK10K sc-eQTL", size = 9.0, face = 2,
      col = lite(C_DATA, -0.30))
  txt(MX + 0.012, Y_IN_TOP - 0.042, "28 immune cell types, cis window TSS +/-1 Mb (hg38)", size = 7.2, col = C_MUT)
  txt(MX + 0.012, Y_IN_TOP - 0.062, "Effect size from per-cell-type summary statistics", size = 7.2, col = C_MUT)
  x2 <- MX + wIn + 0.012
  boxL(x2, yIn, wIn, H_IN, lite(C_OUT, 0.84), C_OUT, lwd = 0.9)
  txt(x2 + 0.012, Y_IN_TOP - 0.019, "OUTCOMES   Ageing phenotypes", size = 9.0, face = 2,
      col = lite(C_OUT, -0.35))
  txt(x2 + 0.012, Y_IN_TOP - 0.042, "Primary: telomere length, frailty index, DNAm age", size = 7.2, col = C_MUT)
  txt(x2 + 0.012, Y_IN_TOP - 0.062, "Extension: mtDNA-CN (Gupta 2026) + 7 outcomes", size = 7.2, col = C_MUT)
  txt(x2 + wIn - 0.010, Y_IN_TOP - 0.019, "2,320 cells", size = 8.0, face = 2,
      col = lite(C_OUT, -0.35), just = "right")

  arr(0.5, Y_IN_TOP - H_IN - 0.002, y_L_top + 0.004)

  layers <- list(
    list(tag = "LAYER 1", ttl = "Cell-type-specific Mendelian randomisation",
         l1 = "cis-MR per (cell type x gene); instruments from GTEx V11 Whole_Blood,",
         l2 = "eQTLGen and TenK10K sc-eQTL; three-source directional concordance",
         l3 = "IVW + weighted median + MR-Egger + MR-PRESSO outlier test",
         res = "60 causal cell x gene pairs (TL 38 / DM 22 / FI 0)   |   18 MR-FDR genes",
         met = list(c("60", "causal cell x gene pairs"),
                    c("18", "MR-FDR genes"),
                    c("3", "instrument sources"))),
    list(tag = "LAYER 2", ttl = "Multi-evidence validation",
         l1 = "coloc.abf two-tier scoring; MR x coloc intersection; entropy",
         l2 = "ranking of shared variants; MR direction vs single-cell DEG",
         l3 = "concordance; single-cell vs bulk scTWAS contrast",
         res = "coloc-positive in 34 genes   |   8-gene core panel, 6 MR-robust",
         met = list(c("34", "coloc-positive genes"),
                    c("8", "core panel genes"),
                    c("6", "MR-robust genes"))),
    list(tag = "LAYER 3", ttl = "Enhancer and chromatin evidence",
         l1 = "Roadmap chromHMM 15-state across 8 immune cell types (hg19);",
         l2 = "lead-SNP overlap classified as Promoter / Enhancer / Bivalent /",
         l3 = "Repressed / Heterochromatin",
         res = "TXN, NFKB1, CAPN15 in T-cell enhancers   |   SYNE2 promoter",
         met = list(c("8", "immune cell types"),
                    c("4", "genes in open chromatin"),
                    c("15", "chromHMM states"))),
    list(tag = "LAYER 4", ttl = "Ageing-state interaction (scDRS)",
         l1 = "TL GWAS -> MAGMA gene property -> GSE157007 single-cell scoring;",
         l2 = "T-subset level stratification; Kitagawa decomposition separating",
         l3 = "intrinsic expression from cell-composition effects",
         res = "Old enriched mcz = +4.80, FDR = 0.004   |   intrinsic 91.3-95.6%",
         met = list(c("+4.80", "Old enrichment mcz"),
                    c("0.004", "FDR"),
                    c("91.4%", "intrinsic share")))
  )

  yTop <- y_L_top
  for (i in seq_along(layers)) {
    L   <- layers[[i]]
    yB  <- yTop - H_L
    CL  <- C_LAYER[i]
    boxL(MX, yB + H_L / 2, W, H_L, lite(CL, 0.86), CL, lwd = 1.1)
    grid.rect(x = unit(MX + 0.003, "npc"), y = unit(yB + H_L / 2, "npc"),
              width = unit(0.014, "npc"), height = unit(H_L - 0.008, "npc"),
              just = "left", gp = gpar(fill = CL, col = NA))
    txt(MX + 0.025, yTop - 0.019, L$tag, size = 9.0, face = 2, col = lite(CL, -0.30))
    txt(MX + 0.128, yTop - 0.019, L$ttl, size = 9.6, face = 2)
    txt(MX + 0.025, yTop - 0.043, L$l1, size = 7.1, col = C_MUT)
    txt(MX + 0.025, yTop - 0.058, L$l2, size = 7.1, col = C_MUT)
    txt(MX + 0.025, yTop - 0.073, L$l3, size = 7.1, col = C_MUT)

    xm <- MX + 0.640
    grid.lines(x = unit(c(xm - 0.016, xm - 0.016), "npc"),
               y = unit(c(yB + 0.014, yTop - 0.012), "npc"),
               gp = gpar(col = lite(CL, 0.30), lwd = 0.9))
    mt_y <- seq(yTop - 0.034, yTop - 0.080, length.out = 3)
    for (k in seq_along(L$met)) {
      ym <- mt_y[k]
      txt(xm, ym, L$met[[k]][1], size = 12.4, face = 2, col = lite(CL, -0.55))
      txt(xm + 0.132, ym - 0.005, L$met[[k]][2], size = 8.8, col = C_MUT)
    }
    txt(MX + W - 0.010, yB + 0.012, L$rtag, size = 6.8,
        col = lite(CL, -0.10), just = "right")

    boxL(MX + 0.025, yB + 0.026, W - 0.038, 0.030,
         lite(CL, 0.72), NA, lwd = 0, r = 0.005)
    txt(MX + 0.028, yB + 0.026, L$res, size = 9.2, face = 2, col = lite(CL, -0.60))

    if (i < length(layers)) arr(0.5, yB - 0.003, yB - GAP_L + 0.003)
    yTop <- yB - GAP_L
  }

  y5c <- y_5_bot + H_L5 / 2
  boxL(MX, y5c, wIn, H_L5, lite(C_L5, 0.86), C_L5, lwd = 1.1)
  grid.rect(x = unit(MX + 0.003, "npc"), y = unit(y5c, "npc"),
            width = unit(0.012, "npc"), height = unit(H_L5 - 0.008, "npc"),
            just = "left", gp = gpar(fill = C_L5, col = NA))
  txt(MX + 0.024, y_5_top - 0.019, "LAYER 5   Drug repurposing and safety", size = 9.0, face = 2,
      col = lite(C_L5, -0.35))
  txt(MX + 0.024, y_5_top - 0.044, "Direction strata: stable 5, conflict 2,", size = 7.2, col = C_MUT)
  txt(MX + 0.024, y_5_top - 0.061, "celltype-dependent 1, undetermined 1", size = 7.2, col = C_MUT)
  txt(MX + 0.024, y_5_top - 0.081, "PheWAS safety (FinnGen R11, 2,202 outcomes):", size = 7.2, col = C_MUT)
  txt(MX + 0.024, y_5_top - 0.098, "moderate 2 (TXN, CAPN15), caution 6", size = 7.2, col = C_MUT)
  txt(MX + 0.024, y_5_bot + 0.018, "11 drugs / 4 genes (Tier 1-3); 1 overlaps the two-gate set", size = 7.6,
      face = 2, col = lite(C_L5, -0.35))

  boxL(x2, y5c, wIn, H_L5, lite(C_GATE, 0.84), C_GATE, lwd = 1.1)
  grid.rect(x = unit(x2 + 0.003, "npc"), y = unit(y5c, "npc"),
            width = unit(0.012, "npc"), height = unit(H_L5 - 0.008, "npc"),
            just = "left", gp = gpar(fill = C_GATE, col = NA))
  txt(x2 + 0.024, y_5_top - 0.019, "UNLOCK GATE   High-tier drug", size = 9.0, face = 2,
      col = lite(C_GATE, -0.35))
  txt(x2 + 0.024, y_5_top - 0.044, "Gate 1 direction stability: 5 of 9 genes pass", size = 7.2, col = C_MUT)
  txt(x2 + 0.024, y_5_top - 0.061, "Gate 2 top-SNP PP.H4 >= 0.80: 6 of 9 pass", size = 7.2, col = C_MUT)
  txt(x2 + 0.024, y_5_top - 0.081, "Nested funnel: 9 -> 7 -> 4 -> 4 -> 4 -> 4", size = 7.2, col = C_MUT)
  txt(x2 + 0.024, y_5_bot + 0.018, "Both gates: 4 of 9 genes; upper bound only", size = 7.6,
      face = 2, col = lite(C_GATE, -0.35))

  yoc <- y_o_bot + H_OUT / 2
  boxL(MX, yoc, W, H_OUT, lite(C_DELIV, 0.86), C_DELIV, lwd = 1.1)
  txt(0.5, y_o_top - 0.018, "DELIVERABLE", size = 7.8, face = 2,
      col = lite(C_DELIV, -0.35), just = "center")
  txt(0.5, y_o_top - 0.040,
      "38 standalone panels across the five layers   |   druggable set reported as an upper bound only",
      size = 7.4, col = C_INK, just = "center")
  txt(0.5, y_o_bot + 0.014,
      "Gate 2 is evaluated under both per-SNP and regional criteria; the two select almost disjoint gene sets",
      size = 6.8, col = C_MUT, just = "center")
}

# ------------------------------------------------------------
#    PDF/SVG -> C:/aging_proj，PNG -> C:/aging_proj/5.0results
# ------------------------------------------------------------
export_workflow <- function(stem, width, height, dpi = 300) {
  outs <- character(0)
  devs <- list(
    pdf = list(f = function(p) grDevices::cairo_pdf(p, width = width, height = height, family = "Arial")),
    svg = list(f = function(p) svglite::svglite(p, width = width, height = height)),
    png = list(f = function(p) grDevices::png(p, width = width, height = height,
                                              units = "in", res = dpi, family = "Arial", type = "cairo"))
  )
  for (fmt in names(devs)) {
    dir <- if (fmt == "png") PROJ_PNG else PROJ_HOME
    if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
    p <- file.path(dir, paste0(stem, ".", fmt))
    devs[[fmt]]$f(p)
    draw_workflow()
    grDevices::dev.off()
    if (!file.exists(p)) stop("status message", p)
    sz <- file.size(p)
    if (sz < 2000) warning("status message", p, " = ", sz, " B")
    outs <- c(outs, sprintf("%s  (%.1f KB)", normalizePath(p, mustWork = TRUE), sz / 1024))
  }
  outs
}

outs <- export_workflow("Fig0_workflow", IN, HGT)
cat(sprintf("status message", IN*25.4, HGT*25.4, length(outs)))
for (o in outs) cat("     ", o, "\n")
