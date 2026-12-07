# 00_theme.R
# Shared plotting infrastructure: palette, theme and print-size helpers.
# Provides theme_aging(), save_split(), palette constants and font floors.
# Sourced by every figure script; keep it at the top level of the project.
#
# ============================================================
# ============================================================
#
#   source("00_theme.R")
#   library(ggplot2)
#   ggplot(df, aes(x, y, colour = lineage)) +
#     scale_colour_manual(values = LIN_PAL) +
#     theme_aging()
#

# ============================================================
# ============================================================
LINEAGE <- c(
  Myeloid      = "#86BA90",
  T_NK         = "#B494AE",
  B            = "#81AAC4",
  Endothelial  = "#CA7578",
  Fibroblast   = "#E9D283",
  Perivascular = "#8E7864"
)
LIN_PAL   <- unname(LINEAGE)
LIN_ORDER <- names(LINEAGE)

LINEAGE_FULLSAT <- c(
  Myeloid = "#52BA65", T_NK = "#C72690", B = "#3D8FC4",
  Endothelial = "#CA2027", Fibroblast = "#E9BB1D", Perivascular = "#8E6339"
)

# ============================================================
# ============================================================
CLUSTER_PAL <- list(
  Myeloid      = c("#648A7A","#6C9581","#7A987F","#86BA90","#A2C9A8","#BECCC3","#D3E1D6"),
  T_NK         = c("#5D5268","#605773","#6A5480","#8A6E92","#9C86A4","#B494AE",
                   "#C3AFC0","#D8CDD6","#E8E0E8"),
  B            = c("#49596E","#536680","#81AAC4","#8FB5C4","#90BFCC","#AECBD5","#D3E5EB"),
  Endothelial  = c("#75495B","#8C545A","#CA7578","#D57E84","#DDA2A6","#E8D0D2"),
  Fibroblast   = c("#91683E","#B58F55","#E9D283","#E8DCA0","#EFE6C2","#F4EEDD"),
  Perivascular = c("#6E5A44","#7E6B51","#8E7864","#A8917D","#C2B29C","#D5C9B8")
)

cluster_ramp <- function(lineage, n) {
  pal <- CLUSTER_PAL[[lineage]]
  if (is.null(pal)) stop("unknown lineage: ", lineage)
  grDevices::colorRampPalette(pal)(n)
}

# ============================================================
# ============================================================
DIVERGING <- c(
  neg   = "#8CB47D",
  neg_d = "#6B8C60",
  pos   = "#8A7294",
  pos_d = "#715C7C",
  zero  = "#9A9A9A"
)

DIVERGING_FULLSAT <- c(neg = "#64B446", neg_d = "#4A8C34", pos = "#7B2484",
                       pos_d = "#602078", zero = "#9A9A9A")

sign_pal <- function(v, neg = "neg", pos = "pos") {
  ifelse(v >= 0, DIVERGING[[pos]], DIVERGING[[neg]])
}

# ============================================================
# ============================================================
NEUTRAL <- c(
  ink   = "#1F2328",
  mut   = "#5B6472",
  axis  = "#303030",
  grid  = "#E4E4EC",
  bg    = "#FFFFFF",
  panel = "#FAFAFA",
  grey1 = "#242424", grey2 = "#3C3C3C", grey3 = "#484848",
  grey4 = "#848484", grey5 = "#909090", grey6 = "#B4B4B4", grey7 = "#C0C0C0"
)
GREYS <- unname(NEUTRAL[paste0("grey", 1:7)])

# ============================================================
# ============================================================
SEMANTIC <- c(
  ok   = "#567D6D", ok_bg   = "#F4F9F6",
  no   = "#A47572", no_bg   = "#FAF4F4",
  warn = "#9A825C", warn_bg = "#FBF8F2",
  pur  = "#8A7C94", pur_bg  = "#F7F5F8"
)

# ============================================================
# ============================================================
SIDE_COL <- c(
  `both active`   = "#8A7294",
  `exposure only` = "#6E9E94",
  `outcome only`  = "#C09273",
  `neither`       = "#D5D8DA"
)

# ============================================================
#
# ============================================================
MUTED <- c(
  teal    = "#709196",
  sage    = "#8C9E8E",
  ochre   = "#C0A685",
  rose    = "#B5959A",
  plum    = "#8C8B9E",
  slate   = "#7D848C",
  sand    = "#D6CEBF",
  clay    = "#A8958B",
  moss    = "#929A7F",
  mauve   = "#A79FA8"
)

MUTED_DIR <- c(
  enriched = "#C0A685",
  depleted = "#8B9AA8",
  ns       = "#C9CBCE"
)

MUTED_SIG <- c(
  `FDR<0.05`   = "#709196",
  `FDR<0.10`   = "#A6BBBE",
  `FDR<0.20`   = "#D3DDDE",
  `ns`         = "#E1E3E5"
)

MUTED_GROUP <- c(
  Old         = "#709196",
  `Cord blood`= "#C0A685",
  Frail       = "#A99498",
  Young       = "#AAB3B8"
)

ramp_muted <- function(n, from = "#EFF4F5", to = "#779096") {
  grDevices::colorRampPalette(c(from, to))(n)
}
ramp_muted_div <- function(n) {
  grDevices::colorRampPalette(c("#8B9AA8", "#C6CFD5", "#F2F2EF", "#DCCBB0", "#C0A685"))(n)
}

GENE_COLOR <- c(
  PLOD1      = "#CA7578",
  BACH2      = "#A98C9E",
  TXN        = "#E9D283",
  NFKB1      = "#86BA90",
  CAPN15     = "#81AAC4",
  HIVEP3     = "#8E7864",
  SYNE2      = "#8C8BA0",
  HLA_DRB5   = "#909090",
  MFN2       = "#B8A464"
)

GENE_COLOR_FULLSAT <- c(
  PLOD1 = "#CA2027", BACH2 = "#C72690", TXN = "#E9BB1D", NFKB1 = "#52BA65",
  CAPN15 = "#3D8FC4", HIVEP3 = "#8E6339", SYNE2 = "#6D5B9E",
  HLA_DRB5 = "#909090", MFN2 = "#B8910F"
)

KEY_CELLTYPE_COLOR <- c(
  CD8_Tem_HLADR  = "#8A6E92",
  CD8_Tem_GZMK   = "#6E9E94",
  Tmem_IL10RA    = "#A8927E",
  CD8_Teff_ZEB2  = "#8FA8A0",
  CD4_Tcm_CCR7hi = "#B8D2CB",
  T_Prolif       = "#DCE8E4"
)

# ============================================================
#
# ============================================================
CLS_ORDER <- c("Promoter", "Enhancer", "Bivalent", "Repressed", "Heterochromatin")
CLS_COL <- c(
  Promoter        = "#4A7382",
  Enhancer        = "#9CC8B4",
  Bivalent        = "#E0CB96",
  Repressed       = "#C2C2C8",
  Heterochromatin = "#6E7178"
)
CLS_COL_FULLSAT <- c(Promoter = "#7B2484", Enhancer = "#C72690", Bivalent = "#E9BB1D",
                     Repressed = "#B9B9C4", Heterochromatin = "#6B7280")

# ============================================================
# ============================================================
PT_FLOOR <- 5.2
PT_FLOOR_TXT <- 7.2

lift_small_text <- function(p, floor_pt = PT_FLOOR) {
  ups <- function(e, cur) {
    if (is.null(cur) || !is.numeric(cur) || !is.finite(cur)) return(cur)
    max(cur, floor_pt)
  }
  th <- p$theme
  for (nm in c("axis.text", "axis.text.x", "axis.text.y",
               "axis.text.x.top", "axis.text.y.right",
               "legend.text", "legend.title", "strip.text",
               "plot.title", "plot.subtitle", "plot.caption")) {
    el <- th[[nm]]
    if (is.null(el)) next
    if (inherits(el, "element_text")) {
      if (is.numeric(el$size) && length(el$size) == 1 && is.finite(el$size)) {
        if (el$size < floor_pt) el$size <- floor_pt
        th[[nm]] <- el
      }
    } else if (inherits(el, "element_blank")) {
      next
    }
  }
  el <- th[["text"]]
  if (inherits(el, "element_text") && is.numeric(el$size) &&
      length(el$size) == 1 && is.finite(el$size) && el$size < floor_pt) {
    el$size <- floor_pt; th[["text"]] <- el
  }
  p$theme <- th
  p
}

enforce_svg_font_floor <- function(path, floor_pt = PT_FLOOR) {
  if (!file.exists(path)) return(invisible(0L))
  raw <- readLines(path, warn = FALSE, encoding = "UTF-8")
  txt <- paste(raw, collapse = "\n")
  txt <- gsubfn_sizefix(txt, floor_pt)
  n <- attr(txt, "nfix")
  if (is.null(n)) n <- 0L
  if (n > 0L) {
    con <- file(path, open = "wb")
    writeBin(charToRaw(txt), con); close(con)
    message("[font-floor] ", basename(path), " : ", n,
            "status message", floor_pt, "status message")
  }
  invisible(n)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

gsubfn_sizefix <- function(txt, fpx) {
  m <- gregexpr("font-size:\\s*([0-9.]+)px", txt)
  if (m[[1]][1] == -1) { attr(txt, "nfix") <- 0L; return(txt) }
  hits <- regmatches(txt, m)[[1]]
  n <- 0L
  for (h in unique(hits)) {
    v <- as.numeric(sub(".*?([0-9.]+)px.*", "\\1", h))
    if (!is.na(v) && v < fpx - 1e-9) {
      txt <- gsub(h, sprintf("font-size: %.2fpx", fpx), txt, fixed = TRUE)
      n <- n + 1L
    }
  }
  attr(txt, "nfix") <- n
  txt
}

# ============================================================
# ============================================================
theme_aging <- function(base_size = 9, base_family = "Arial",
                        grid = c("y", "x", "both", "none")) {
  grid <- match.arg(grid)
  dm <- function(x) max(x, PT_FLOOR)
  th <- ggplot2::theme_bw(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      panel.background  = ggplot2::element_rect(fill = NEUTRAL[["bg"]], colour = NA),
      plot.background   = ggplot2::element_rect(fill = NEUTRAL[["bg"]], colour = NA),
      panel.border      = ggplot2::element_blank(),
      axis.line         = ggplot2::element_line(colour = NEUTRAL[["axis"]], linewidth = 0.4),
      axis.ticks        = ggplot2::element_line(colour = NEUTRAL[["axis"]], linewidth = 0.4),
      axis.ticks.length = ggplot2::unit(1.6, "pt"),
      axis.text         = ggplot2::element_text(colour = NEUTRAL[["axis"]], size = dm(base_size - 0.5)),
      axis.title        = ggplot2::element_text(colour = NEUTRAL[["ink"]], size = dm(base_size + 0.5)),
      plot.title        = ggplot2::element_text(colour = NEUTRAL[["ink"]],
                                                size = dm(base_size + 1.5), hjust = 0,
                                                margin = ggplot2::margin(b = 4)),
      plot.subtitle     = ggplot2::element_text(colour = NEUTRAL[["mut"]], size = dm(base_size - 0.5)),
      strip.background  = ggplot2::element_rect(fill = NEUTRAL[["panel"]], colour = NA),
      strip.text        = ggplot2::element_text(colour = NEUTRAL[["ink"]], size = dm(base_size),
                                                face = "bold"),
      legend.background = ggplot2::element_blank(),
      legend.key        = ggplot2::element_blank(),
      legend.text       = ggplot2::element_text(colour = NEUTRAL[["ink"]], size = dm(base_size - 0.5)),
      legend.title      = ggplot2::element_text(colour = NEUTRAL[["ink"]], size = dm(base_size)),
      legend.margin     = ggplot2::margin(0, 0, 0, 0),
      plot.margin       = ggplot2::margin(4, 6, 4, 4)
    )
  th <- th + switch(grid,
    y    = ggplot2::theme(panel.grid.major.y = ggplot2::element_line(colour = NEUTRAL[["grid"]], linewidth = 0.3),
                          panel.grid.major.x = ggplot2::element_blank(),
                          panel.grid.minor   = ggplot2::element_blank()),
    x    = ggplot2::theme(panel.grid.major.x = ggplot2::element_line(colour = NEUTRAL[["grid"]], linewidth = 0.3),
                          panel.grid.major.y = ggplot2::element_blank(),
                          panel.grid.minor   = ggplot2::element_blank()),
    both = ggplot2::theme(panel.grid.major   = ggplot2::element_line(colour = NEUTRAL[["grid"]], linewidth = 0.3),
                          panel.grid.minor   = ggplot2::element_blank()),
    none = ggplot2::theme(panel.grid = ggplot2::element_blank())
  )
  th
}

theme_aging_void <- function(base_size = 9, base_family = "Arial") {
  ggplot2::theme_void(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = NEUTRAL[["bg"]], colour = NA),
      legend.background = ggplot2::element_blank(),
      legend.key = ggplot2::element_blank(),
      text = ggplot2::element_text(colour = NEUTRAL[["ink"]])
    )
}

# ============================================================
# ============================================================
S_CAP <- 0.44
lite <- function(hex, f = 0.86) {
  r <- grDevices::col2rgb(hex)[, 1] / 255
  if (f >= 0) {
    out <- r + (1 - r) * f
    return(grDevices::rgb(out[1], out[2], out[3]))
  }
  hsv <- grDevices::rgb2hsv(r[1], r[2], r[3])
  v   <- max(0.12, hsv[3] * (1 + f))
  s   <- min(hsv[2], S_CAP - 0.02)
  o   <- grDevices::col2rgb(grDevices::hsv(hsv[1], s, v))
  out <- c(o[1, 1], o[2, 1], o[3, 1]) / 255
  chk <- grDevices::rgb2hsv(out[1], out[2], out[3])
  if (chk[2] > S_CAP) {
    o2  <- grDevices::col2rgb(grDevices::hsv(chk[1], S_CAP - 0.03, chk[3]))
    out <- c(o2[1, 1], o2[2, 1], o2[3, 1]) / 255
  }
  grDevices::rgb(out[1], out[2], out[3])
}

# ============================================================
# ============================================================
PROJ_HOME <- "C:/aging_proj"
PROJ_PNG  <- "C:/aging_proj/5.0results"

# ============================================================
# ------------------------------------------------------------
#
# ============================================================
print_mode_on <- function() nzchar(Sys.getenv("AGING_PRINT_MODE", ""))

print_box_lookup <- local({
  cache_path <- NULL
  cache <- data.frame()
  function(stem) {
    csv <- Sys.getenv("AGING_PRINT_BOX", "")
    if (!identical(csv, cache_path)) {
      cache_path <<- csv
      cache <<- if (nzchar(csv) && file.exists(csv)) {
        utils::read.csv(csv, stringsAsFactors = FALSE)
      } else {
        data.frame()
      }
      if (nrow(cache) &&
          !all(c("stem", "target_w_in", "target_h_in") %in% names(cache))) {
        stop("status message", csv)
      }
    }
    if (!nrow(cache)) return(NULL)
    hit <- cache[cache$stem == stem, , drop = FALSE]
    if (!nrow(hit)) return(NULL)
    list(w_in = as.numeric(hit$target_w_in[1]),
         h_in = as.numeric(hit$target_h_in[1]),
         figure = as.character(hit$figure[1]),
         panel = as.character(hit$panel[1]),
         role = as.character(hit$role[1]))
  }
})

save_split <- function(plot, stem, width = 3.5, height = 3.0, dpi = 300,
                       vec_dir = PROJ_HOME, png_dir = PROJ_PNG,
                       formats = c("pdf", "svg", "png"),
                       font_floor = PT_FLOOR) {
  if (print_mode_on()) {
    ov <- print_box_lookup(stem)
    if (!is.null(ov)) {
      message(sprintf("[print-box] %s: %.1f x %.1f mm -> %.1f x %.1f mm (Fig %s%s)",
                      stem, width * 25.4, height * 25.4,
                      ov$w_in * 25.4, ov$h_in * 25.4, ov$figure, ov$panel))
      width <- ov$w_in
      height <- ov$h_in
    } else {
      message("[print-box] ", stem, ": NOT in the box table, keeping native size")
    }
    root <- Sys.getenv("AGING_PRINT_OUT", "")
    if (nzchar(root)) {
      vec_dir <- root
      png_dir <- file.path(root, "png")
    }
    font_floor <- max(font_floor, 6.0)
    dpi <- max(dpi, 600)
  }
  for (d in c(vec_dir, png_dir)) if (!dir.exists(d)) dir.create(d, recursive = TRUE)
  plot <- lift_small_text(plot, floor_pt = font_floor)
  out <- character(0)
  for (f in formats) {
    dir <- if (f == "png") png_dir else vec_dir
    p <- file.path(dir, paste0(stem, ".", f))
    if (f == "pdf") {
      grDevices::cairo_pdf(p, width = width, height = height, family = "Arial")
      print(plot); grDevices::dev.off()
    } else if (f == "svg") {
      svglite::svglite(p, width = width, height = height)
      print(plot); grDevices::dev.off()
      enforce_svg_font_floor(p, floor_pt = font_floor)
    } else {
      grDevices::png(p, width = width, height = height, units = "in",
                     res = dpi, family = "Arial", type = "cairo")
      print(plot); grDevices::dev.off()
    }
    if (!file.exists(p)) stop("status message", p)
    if (file.size(p) < 2000) warning("status message", p, " = ", file.size(p), " B")
    out <- c(out, normalizePath(p, mustWork = TRUE))
  }
  message("[save_split] ", length(out), " file | ", paste(basename(out), collapse = ", "))
  invisible(out)
}

save_all <- function(plot, stem, outdir = ".", width = 3.5, height = 3.0,
                     formats = c("pdf", "svg", "png"), dpi = 300) {
  save_split(plot, stem, width = width, height = height, dpi = dpi,
             vec_dir = outdir, png_dir = outdir, formats = formats)
}

# ============================================================
# ============================================================
set_aging_par <- function(mar = c(3, 3, 2, 1), mgp = c(1.6, 0.4, 0), tcl = -0.25,
                          family = "Arial", base = 9) {
  graphics::par(mar = mar, mgp = mgp, tcl = tcl, family = family, ps = base,
                col.axis = NEUTRAL[["axis"]], col.lab = NEUTRAL[["ink"]],
                col.main = NEUTRAL[["ink"]], bg = NEUTRAL[["bg"]],
                xpd = FALSE)
}

safe_ramp <- function(x, pal = c("#F5F3F7", "#8A7294")) {
  r <- range(x, na.rm = TRUE)
  if (!is.finite(diff(r)) || diff(r) == 0) return(rep(pal[1], length(x)))
  grDevices::colorRampPalette(pal)(100)[
    as.integer(cut(x, breaks = 100, labels = FALSE, include.lowest = TRUE))]
}

cat("[theme] loaded |", length(LINEAGE), "lineages |",
    length(GENE_COLOR), "gene colors |", length(CLS_COL), "chromatin classes |",
    "purple kept at ~50% area (T_NK/KEY#1/SIDE/DIVERGING) | save_split() ready",
    if (print_mode_on()) " | ** PRINT BOX MODE ON **" else "", "\n")
