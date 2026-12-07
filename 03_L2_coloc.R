# 03_L2_coloc.R
# Layer 2: colocalization across source x cis window x prior. This is the
# cis-window rerun that supersedes the earlier saturated matrix.
# Inputs : GTEx V11 Whole Blood, eQTLGen, TenK10K summary statistics.
# Outputs: regional posteriors per gene x source x window, prior-ladder spans.
#
## ═══════════════════════════════════════════════════════════════════════════════
##
##
##
##
##   LC_ALL=en_US.UTF-8 "/c/Program Files/R/R-4.5.0/bin/Rscript.exe" \
##       "$(cygpath -w 2.16mtDNA_CN_panel_cis_coloc.R)" [all|TXN|PLOD1,...]
## ═══════════════════════════════════════════════════════════════════════════════
rm(list = ls())
suppressPackageStartupMessages({
  library(data.table); library(coloc); library(Rsamtools); library(GenomicRanges); library(IRanges)
})
options(stringsAsFactors = FALSE)

local({
  base_cat <- base::cat
  cat <- function(..., file = "", sep = " ", fill = FALSE, labels = NULL, append = FALSE) {
    base_cat(..., file = file, sep = sep, fill = fill, labels = labels, append = append)
    if (identical(file, "")) flush(stdout())
  }
  assign("cat", cat, envir = globalenv())
})

PROJ <- "status message"
MT   <- file.path(PROJ, "status message")
OUTD <- file.path(PROJ, "5.0results")
RAW  <- file.path(PROJ, "status message")
EQG  <- file.path(PROJ, "status message")
GTXF <- file.path(PROJ, "GTEx_V11/Whole_Blood_coloc.rdata")

P12_MAIN <- 1e-5
WINS     <- c(100000, 250000, 1000000)
WIN_TAG  <- c("100kb", "250kb", "1Mb")
MIN_SNP  <- 50
H4_HI    <- 0.80
H4_LO    <- 0.50

log_lines <- character()
say <- function(...) { s <- sprintf(...); log_lines <<- c(log_lines, s); cat(s, "\n") }

panel <- data.frame(
  gene      = c("TXN","CAPN15","PLOD1","BACH2","NFKB1","HIVEP3","SYNE2","MAPKAPK3","HLA-DRB5"),
  ensg      = c("ENSG00000136810","ENSG00000103326","ENSG00000083444","ENSG00000112182",
                "ENSG00000109320","ENSG00000127124","ENSG00000054654","ENSG00000114738",
                "ENSG00000198502"),
  chr       = c(9L,16L,1L,6L,4L,1L,14L,3L,6L),
  hg38_start= c(110243810,527712,11934205,89926528,102501331,41506365,63761899,50611520,32517353),
  hg38_end  = c(110256507,554636,11975538,90296908,102617302,42035925,64226433,50649291,32530287),
  hg19_start= c(113006091,577717,11994262,90636248,103422486,41972036,64319683,50648951,32485120),
  hg19_end  = c(113018920,604636,12035595,91006627,103538459,42501596,64693165,50668720,32498064),
  stringsAsFactors = FALSE
)
GENE_NOTE <- list(
  "TXN"      = "status message",
  "HLA-DRB5" = "status message",
  "BACH2"    = "status message",
  "PLOD1"    = "status message"
)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0 && args[1] != "all") {
  sel <- strsplit(args[1], ",")[[1]]
  panel <- panel[panel$gene %in% sel, ]
  if (nrow(panel) == 0) stop("status message", args[1])
}

outcomes <- data.frame(
  acc = c("GCST90840190", "GCST90840191"),
  trait = c("mtDNA copy number (adjusted)", "Raw mtDNA copy number"),
  N = c(401245, 401245), stringsAsFactors = FALSE
)

say("========================================================================")
say("2.16  Panel cis-window coloc   %s   (%s)", format(Sys.time()), R.version.string)
say("status message", nrow(panel), paste(panel$gene, collapse = ", "))
say("status message", paste(WIN_TAG, collapse = "/"), WIN_TAG[1], P12_MAIN)
say("status message", paste(outcomes$acc, collapse = " + "))
say("========================================================================")

## ═══════════════════════════════════════════════════════════════════════════════
## ═══════════════════════════════════════════════════════════════════════════════
OUT_CACHE <- new.env(parent = emptyenv())
read_outcome_region <- function(acc, N, chr, lo, hi) {
  key <- sprintf("%s|%d|%d|%d", acc, chr, lo, hi)
  if (!is.null(OUT_CACHE[[key]])) return(OUT_CACHE[[key]])
  f <- file.path(MT, acc, paste0(acc, ".h.tsv.gz"))
  if (!file.exists(f)) stop("status message", f)
  tbx <- Rsamtools::TabixFile(f, paste0(f, ".tbi"))
  gr  <- GenomicRanges::GRanges(as.character(chr), IRanges::IRanges(lo, hi))
  r   <- Rsamtools::scanTabix(tbx, param = gr)[[1]]
  if (length(r) == 0) { OUT_CACHE[[key]] <- NULL; return(NULL) }
  txt <- gsub("\r", "", r)
  d <- fread(text = paste(txt, collapse = "\n"), sep = "\t", header = FALSE,
             data.table = FALSE, colClasses = "character", showProgress = FALSE)
  hdr <- c("chromosome","base_pair_location","effect_allele","other_allele","beta",
           "standard_error","effect_allele_frequency","p_value","variant_id","rsid",
           "n","hm_coordinate_conversion","hm_code")
  names(d)[seq_len(min(ncol(d), length(hdr)))] <- hdr[seq_len(min(ncol(d), length(hdr)))]
  for (cc in c("base_pair_location","beta","standard_error","effect_allele_frequency","p_value"))
    d[[cc]] <- suppressWarnings(as.numeric(d[[cc]]))
  d <- d[d$chromosome == as.character(chr) & !is.na(d$rsid) & nzchar(d$rsid) & d$rsid != "#NA", ]
  d <- d[!duplicated(d$rsid), ]
  d$samplesize <- N
  d$varbeta <- d$standard_error^2
  d$MAF <- pmin(d$effect_allele_frequency, 1 - d$effect_allele_frequency)
  d$z <- d$beta / d$standard_error
  d <- d[is.finite(d$beta) & is.finite(d$varbeta) & d$varbeta > 0 &
           is.finite(d$MAF) & d$MAF > 0 & d$MAF < 0.5, ]
  if (nrow(d) == 0) { OUT_CACHE[[key]] <- NULL; return(NULL) }
  say("status message",
      acc, chr, format(lo, big.mark = ","), format(hi, big.mark = ","),
      nrow(d), min(d$p_value, na.rm = TRUE))
  OUT_CACHE[[key]] <- d
  d
}

say("status message")
for (i in seq_len(nrow(panel))) {
  for (w in seq_along(WINS)) {
    K <- WINS[w]
    lo <- max(1, panel$hg38_start[i] - K); hi <- panel$hg38_end[i] + K
    for (j in seq_len(nrow(outcomes)))
      read_outcome_region(outcomes$acc[j], outcomes$N[j], panel$chr[i], lo, hi)
  }
}
say("status message", length(ls(OUT_CACHE)))

## ═══════════════════════════════════════════════════════════════════════════════
## ═══════════════════════════════════════════════════════════════════════════════
GTX <- new.env(parent = emptyenv())
if (file.exists(GTXF)) {
  e <- new.env(); load(GTXF, envir = e)
  cd <- as.data.frame(get("colocdat", envir = e)); rm(e)
  cd$gene <- as.character(cd$gene)
  cd$chr  <- as.character(cd$chr)
  for (cc in c("beta","se","eaf","p","pos","samplesize","MAF","varbeta","z"))
    cd[[cc]] <- suppressWarnings(as.numeric(cd[[cc]]))
  GTX$cd <- cd
  say("status message", nrow(cd), length(unique(cd$gene)))
} else say("status message", GTXF)

read_exp_gtex <- function(gene, chr, lo, hi) {
  cd <- GTX$cd
  t <- cd[cd$gene == gene & cd$chr == as.character(chr) & cd$pos >= lo & cd$pos <= hi, ]
  if (nrow(t) == 0) return(NULL)
  out <- data.frame(SNP = t$SNP, ea = t$effect_allele, oa = t$other_allele,
                    beta = t$beta, se = t$se, p = t$p, MAF = t$MAF,
                    N = stats::median(t$samplesize, na.rm = TRUE),
                    stringsAsFactors = FALSE)
  out <- out[stats::complete.cases(out) & is.finite(out$beta) & is.finite(out$MAF) &
               out$MAF > 0 & out$MAF < 0.5, ]
  out <- out[!duplicated(out$SNP), ]
  if (nrow(out) == 0) return(NULL)
  out$varbeta <- out$se^2
  out[is.finite(out$varbeta) & out$varbeta > 0, ]
}

EQ <- new.env(parent = emptyenv())
read_exp_eqtlgen <- function(ensg, chr, lo, hi) {
  if (is.null(EQ[[ensg]])) {
    f <- file.path(EQG, paste0(ensg, "_coloc.rdata"))
    if (!file.exists(f)) { EQ[[ensg]] <- data.frame(); return(NULL) }
    e <- new.env(); load(f, envir = e)
    q <- as.data.frame(get("colocdat", envir = e)); rm(e)
    q$chr <- as.character(q$chr)
    for (cc in c("beta","se","eaf","p","pos","samplesize","MAF","varbeta","z"))
      q[[cc]] <- suppressWarnings(as.numeric(q[[cc]]))
    EQ[[ensg]] <- q
  }
  q <- EQ[[ensg]]
  if (nrow(q) == 0) return(NULL)
  t <- q[q$chr == as.character(chr) & q$pos >= lo & q$pos <= hi, ]
  if (nrow(t) == 0) return(NULL)
  out <- data.frame(SNP = t$SNP, ea = t$effect_allele, oa = t$other_allele,
                    beta = t$beta, se = t$se, p = t$p, MAF = t$MAF,
                    N = stats::median(t$samplesize, na.rm = TRUE),
                    stringsAsFactors = FALSE)
  out <- out[stats::complete.cases(out) & is.finite(out$beta) & is.finite(out$MAF) &
               out$MAF > 0 & out$MAF < 0.5, ]
  out <- out[!duplicated(out$SNP), ]
  if (nrow(out) == 0) return(NULL)
  out$varbeta <- out$se^2
  out[is.finite(out$varbeta) & out$varbeta > 0, ]
}

read_tenk_file <- function(f) {
  d <- fread(f, data.table = FALSE, showProgress = FALSE)
  for (cc in c("CHR","POS","AF_Allele2","BETA","SE","p.value","N"))
    d[[cc]] <- suppressWarnings(as.numeric(d[[cc]]))
  d$gene <- as.character(d$gene)
  d
}
slice_tenk <- function(d, ensg, chr, lo, hi) {
  t <- d[d$gene == ensg & d$CHR == chr & d$POS >= lo & d$POS <= hi, ]
  if (nrow(t) == 0) return(NULL)
  out <- data.frame(SNP = t$SNP, ea = t$Allele2, oa = t$Allele1,
                    beta = t$BETA, se = t$SE, p = t$p.value,
                    MAF = pmin(t$AF_Allele2, 1 - t$AF_Allele2),
                    N = stats::median(t$N, na.rm = TRUE), stringsAsFactors = FALSE)
  out <- out[stats::complete.cases(out) & is.finite(out$beta) & is.finite(out$MAF) &
               out$MAF > 0 & out$MAF < 0.5, ]
  out <- out[!duplicated(out$SNP), ]
  if (nrow(out) == 0) return(NULL)
  out$varbeta <- out$se^2
  out[is.finite(out$varbeta) & out$varbeta > 0, ]
}

## ═══════════════════════════════════════════════════════════════════════════════
## ═══════════════════════════════════════════════════════════════════════════════
align_to_outcome <- function(exp, out_d) {
  if (is.null(exp) || nrow(exp) == 0 || is.null(out_d) || nrow(out_d) == 0) return(NULL)
  oc <- out_d[, c("rsid","effect_allele","other_allele","beta","standard_error",
                  "p_value","MAF","varbeta")]
  names(oc) <- c("SNP","effect_allele","other_allele","beta.out","se.out",
                 "p_value","MAF.out","varbeta.out")
  exp <- exp[, c("SNP","ea","oa","beta","se","p","MAF","N","varbeta")]
  m <- merge(exp, oc, by = "SNP")
  if (nrow(m) == 0) return(NULL)
  oknum <- is.finite(m$beta) & is.finite(m$beta.out) &
           is.finite(m$varbeta) & is.finite(m$varbeta.out) &
           is.finite(m$MAF) & is.finite(m$MAF.out) &
           m$varbeta > 0 & m$varbeta.out > 0
  m <- m[oknum, , drop = FALSE]
  if (nrow(m) == 0) return(NULL)
  e <- toupper(m$ea); o <- toupper(m$oa)
  oe <- toupper(m$effect_allele); oo <- toupper(m$other_allele)
  m$flip <- ifelse(e == oe & o == oo, 1L, ifelse(e == oo & o == oe, -1L, NA_integer_))
  palin <- (e == "A" & o == "T") | (e == "T" & o == "A") | (e == "C" & o == "G") | (e == "G" & o == "C")
  m$flip[palin & abs(m$MAF - 0.5) < 0.05] <- NA_integer_
  m <- m[!is.na(m$flip), ]
  if (nrow(m) == 0) return(NULL)
  m$beta_aligned <- m$beta * m$flip
  m
}

## ═══════════════════════════════════════════════════════════════════════════════
## ═══════════════════════════════════════════════════════════════════════════════
run_coloc <- function(m, out_d, label, p12 = P12_MAIN) {
  if (is.null(m) || nrow(m) < MIN_SNP) return(NULL)
  d1 <- list(snp = m$SNP, beta = m$beta_aligned, varbeta = m$varbeta,
             N = m$N[1], MAF = m$MAF, type = "quant")
  d2 <- list(snp = m$SNP, beta = m$beta.out, varbeta = m$varbeta.out,
             N = out_d$samplesize[1], MAF = m$MAF.out, type = "quant")
  r <- NULL
  tryCatch({
    invisible(utils::capture.output(
      r <- suppressMessages(suppressWarnings(
        coloc.abf(dataset1 = d1, dataset2 = d2, p12 = p12))),
      type = "output"))
  }, error = function(e) { say("status message",
                               label, length(d1$beta), length(d2$beta),
                               conditionMessage(e)); NULL })
  if (is.null(r) || !is.list(r) || is.null(r$summary)) return(NULL)
  s <- r$summary; res <- r$results
  i <- which.max(res$SNP.PP.H4)
  top <- m[m$SNP == res$snp[i], ][1, ]
  b_exp <- as.numeric(top$beta_aligned); b_out <- as.numeric(top$beta.out)
  data.frame(label = label, nSNP = as.integer(s[["nsnps"]]),
             PP.H0 = s[["PP.H0.abf"]], PP.H1 = s[["PP.H1.abf"]],
             PP.H2 = s[["PP.H2.abf"]], PP.H3 = s[["PP.H3.abf"]], PP.H4 = s[["PP.H4.abf"]],
             top_snp = res$snp[i], top_SNP_PP.H4 = res$SNP.PP.H4[i],
             top_beta_exp = b_exp, top_beta_out = b_out,
             sign_agree = ifelse(length(b_exp) && length(b_out) && is.finite(b_exp) && is.finite(b_out),
                                 sign(b_exp) == sign(b_out), NA),
             p12 = p12, stringsAsFactors = FALSE)
}

## ═══════════════════════════════════════════════════════════════════════════════
## ═══════════════════════════════════════════════════════════════════════════════
say("status message")
RES <- list(); k <- 0
for (i in seq_len(nrow(panel))) {
  g <- panel$gene[i]; ensg <- panel$ensg[i]; chr <- panel$chr[i]
  for (w in seq_along(WINS)) {
    K <- WINS[w]
    lo38 <- max(1, panel$hg38_start[i] - K); hi38 <- panel$hg38_end[i] + K
    lo19 <- max(1, panel$hg19_start[i] - K); hi19 <- panel$hg19_end[i] + K
    exps <- list()
    eg <- read_exp_gtex(g, chr, lo38, hi38)
    if (!is.null(eg)) exps[[paste0("GTEx_WB~", g)]] <- eg
    ee <- read_exp_eqtlgen(ensg, chr, lo19, hi19)
    if (!is.null(ee)) exps[[paste0("eQTLGen~", g)]] <- ee
    if (length(exps) == 0) next
    for (src in names(exps)) {
      for (j in seq_len(nrow(outcomes))) {
        acc <- outcomes$acc[j]
        o <- OUT_CACHE[[sprintf("%s|%d|%d|%d", acc, chr, lo38, hi38)]]
        m <- align_to_outcome(exps[[src]], o)
        if (is.null(m)) { next }
        rr <- run_coloc(m, o, sprintf("%s | %s | %s | %s", g, src, WIN_TAG[w], acc))
        if (is.null(rr)) { next }
        rr$gene <- g
        rr$source <- sub("~.*$", "", src)      # "GTEx_WB~TXN" -> "GTEx_WB"
        rr$ctx <- "Whole_Blood"
        rr$window <- WIN_TAG[w]; rr$outcome <- acc
        rr$nSNP_shared <- nrow(m); rr$nSNP_exp <- nrow(exps[[src]])
        rr$p_min_exp <- min(m$p, na.rm = TRUE); rr$p_min_out <- min(m$p_value, na.rm = TRUE)
        k <- k + 1; RES[[k]] <- rr
      }
    }
  }
}
say("status message", length(RES))
if (length(RES)) {
  tmp <- do.call(rbind, RES)
  say("status message")
  for (i in seq_len(nrow(tmp))) {
    say("status message",
        tmp$gene[i], tmp$source[i], tmp$window[i], tmp$outcome[i],
        tmp$nSNP_shared[i], tmp$nSNP_exp[i], tmp$PP.H4[i],
        ifelse(tmp$PP.H4[i] >= 0.8, " *", "  "), tmp$top_snp[i],
        as.character(tmp$sign_agree[i]))
  }
}

## ═══════════════════════════════════════════════════════════════════════════════
## ═══════════════════════════════════════════════════════════════════════════════
say("status message")
fs <- list.files(RAW, pattern = "_9gene[.]tsv$")
say("status message", length(fs))
for (fi in fs) {
  ct <- gsub("_9gene[.]tsv$", "", fi)
  d <- tryCatch(read_tenk_file(file.path(RAW, fi)),
                error = function(e) { say("status message", fi, conditionMessage(e)); NULL })
  if (is.null(d)) next
  nthis <- 0
  for (i in seq_len(nrow(panel))) {
    g <- panel$gene[i]; ensg <- panel$ensg[i]; chr <- panel$chr[i]
    for (w in seq_along(WINS)) {
      K <- WINS[w]
      lo38 <- max(1, panel$hg38_start[i] - K); hi38 <- panel$hg38_end[i] + K
      ex <- slice_tenk(d, ensg, chr, lo38, hi38)
      if (is.null(ex)) next
      for (j in seq_len(nrow(outcomes))) {
        acc <- outcomes$acc[j]
        o <- OUT_CACHE[[sprintf("%s|%d|%d|%d", acc, chr, lo38, hi38)]]
        m <- align_to_outcome(ex, o)
        if (is.null(m)) next
        rr <- run_coloc(m, o, sprintf("%s | TenK10K~%s | %s | %s", g, ct, WIN_TAG[w], acc))
        if (is.null(rr)) next
        rr$gene <- g; rr$source <- "TenK10K"; rr$ctx <- ct
        rr$window <- WIN_TAG[w]; rr$outcome <- acc
        rr$nSNP_shared <- nrow(m); rr$nSNP_exp <- nrow(ex)
        rr$p_min_exp <- min(m$p, na.rm = TRUE); rr$p_min_out <- min(m$p_value, na.rm = TRUE)
        k <- k + 1; RES[[k]] <- rr; nthis <- nthis + 1
      }
    }
  }
  say("status message", ct, nthis)
  rm(d); gc(verbose = FALSE)
}

Rall <- do.call(rbind, RES)
if (is.null(Rall) || nrow(Rall) == 0) {
  say("status message")
  writeLines(log_lines, file.path(OUTD, "2.16panel_cis_coloc_run.log")); quit(status = 1)
}
Rall <- Rall[order(Rall$gene, -Rall$PP.H4), ]
say("status message",
    nrow(Rall), length(unique(Rall$gene)), length(unique(Rall$source)))

## ═══════════════════════════════════════════════════════════════════════════════
## ═══════════════════════════════════════════════════════════════════════════════
say("status message")
main_win <- Rall[Rall$window == WIN_TAG[1], ]
targets <- main_win[main_win$source != "TenK10K", ]
for (g in unique(main_win$gene)) {
  sub <- main_win[main_win$gene == g & main_win$source == "TenK10K", ]
  if (nrow(sub) == 0) next
  sub <- sub[order(-sub$PP.H4), ]
  targets <- rbind(targets, sub[seq_len(min(3, nrow(sub))), ])
}
say("status message", nrow(targets))

RES_S <- list(); ks <- 0
for (t_i in seq_len(nrow(targets))) {
  g <- targets$gene[t_i]; src <- targets$source[t_i]; ct <- targets$ctx[t_i]
  acc <- targets$outcome[t_i]
  i <- which(panel$gene == g); K <- WINS[1]
  lo38 <- max(1, panel$hg38_start[i] - K); hi38 <- panel$hg38_end[i] + K
  lo19 <- max(1, panel$hg19_start[i] - K); hi19 <- panel$hg19_end[i] + K
  if (src == "GTEx_WB") {
    ex <- read_exp_gtex(g, panel$chr[i], lo38, hi38)
  } else if (src == "eQTLGen") {
    ex <- read_exp_eqtlgen(panel$ensg[i], panel$chr[i], lo19, hi19)
  } else {
    d <- tryCatch(read_tenk_file(file.path(RAW, paste0(ct, "_9gene.tsv"))),
                  error = function(e) NULL)
    ex <- if (is.null(d)) NULL else slice_tenk(d, panel$ensg[i], panel$chr[i], lo38, hi38)
    rm(d)
  }
  o <- OUT_CACHE[[sprintf("%s|%d|%d|%d", acc, panel$chr[i], lo38, hi38)]]
  m <- align_to_outcome(ex, o)
  if (is.null(m)) next
  for (p12 in c(1e-6, 1e-5, 1e-4)) {
    rr <- run_coloc(m, o, sprintf("%s | %s | %s | %s", g, src, WIN_TAG[1], acc), p12 = p12)
    if (is.null(rr)) next
    rr$gene <- g; rr$source <- src; rr$ctx <- ct; rr$window <- WIN_TAG[1]
    rr$outcome <- acc; rr$nSNP_shared <- nrow(m)
    ks <- ks + 1; RES_S[[ks]] <- rr
  }
}
Rsen <- if (length(RES_S)) do.call(rbind, RES_S) else data.frame()

## ═══════════════════════════════════════════════════════════════════════════════
## ═══════════════════════════════════════════════════════════════════════════════
say("status message", WIN_TAG[1])
PRIM <- "GCST90840190"; CTRL <- "GCST90840191"
pick <- function(df, src, win, acc) {
  z <- df$PP.H4[df$source == src & df$window == win & df$outcome == acc]
  if (length(z)) z[1] else NA_real_
}
pickf <- function(df, src, win, acc, col) {
  z <- df[[col]][df$source == src & df$window == win & df$outcome == acc]
  if (length(z)) z[1] else NA_real_
}
V <- list()
for (g in unique(Rall$gene)) {
  sub  <- Rall[Rall$gene == g, ]
  bulk <- sub[sub$source %in% c("GTEx_WB", "eQTLGen"), ]
  tenk <- sub[sub$source == "TenK10K", ]
  nsrc <- length(unique(bulk$source))
  h4_g0 <- pick(bulk, "GTEx_WB",  WIN_TAG[1], PRIM)
  h4_e0 <- pick(bulk, "eQTLGen",  WIN_TAG[1], PRIM)
  h4_gw <- bulk$PP.H4[bulk$source == "GTEx_WB" & bulk$outcome == PRIM]
  h4_ew <- bulk$PP.H4[bulk$source == "eQTLGen" & bulk$outcome == PRIM]
  win_span <- paste(sprintf("GTEx:%.3f-%.3f", ifelse(length(h4_gw), min(h4_gw), NA), ifelse(length(h4_gw), max(h4_gw), NA)),
                    sprintf("eQTLGen:%.3f-%.3f", ifelse(length(h4_ew), min(h4_ew), NA), ifelse(length(h4_ew), max(h4_ew), NA)),
                    sep = " ; ")
  h4_g1 <- pick(bulk, "GTEx_WB",  WIN_TAG[1], CTRL)
  h4_e1 <- pick(bulk, "eQTLGen",  WIN_TAG[1], CTRL)
  h1_g0 <- bulk$PP.H1[bulk$source == "GTEx_WB" & bulk$window == WIN_TAG[1] & bulk$outcome == PRIM]
  h1_e0 <- bulk$PP.H1[bulk$source == "eQTLGen" & bulk$window == WIN_TAG[1] & bulk$outcome == PRIM]
  h1_g0 <- if (length(h1_g0)) h1_g0[1] else NA_real_
  h1_e0 <- if (length(h1_e0)) h1_e0[1] else NA_real_
  if (nrow(tenk)) {
    i_best <- which.max(tenk$PP.H4)
    h4_t <- tenk$PP.H4[i_best]; ct_best <- tenk$ctx[i_best]; win_best <- tenk$window[i_best]
    n_cells_h4hi <- length(unique(tenk$ctx[tenk$PP.H4 >= H4_HI]))
  } else { h4_t <- NA_real_; ct_best <- ""; win_best <- ""; n_cells_h4hi <- 0 }
  s2 <- if (nrow(Rsen)) Rsen[Rsen$gene == g & Rsen$outcome == PRIM &
                              Rsen$source %in% c("GTEx_WB", "eQTLGen"), ] else data.frame()
  if (nrow(s2)) {
    bysrc <- split(s2, s2$source)
    rob   <- vapply(bysrc, function(z) min(z$PP.H4) >= H4_HI, logical(1))
    p12_robust <- paste(names(rob)[rob], collapse = "+"); if (p12_robust == "") p12_robust <- "none"
    p12_lo <- vapply(bysrc, function(z) min(z$PP.H4), numeric(1))
    p12_hi <- vapply(bysrc, function(z) max(z$PP.H4), numeric(1))
    p12_range <- paste(sprintf("%s:%.3f-%.3f", names(bysrc), p12_lo, p12_hi), collapse = " ; ")
    p12_min_all <- min(p12_lo); p12_at_1e5 <- min(vapply(bysrc, function(z)
      z$PP.H4[which.min(abs(z$p12 - 1e-5))], numeric(1)))
  } else { p12_robust <- "NA"; p12_range <- "NA"; p12_min_all <- NA_real_; p12_at_1e5 <- NA_real_ }
  dirvec <- sub$sign_agree[!is.na(sub$sign_agree)]
  dir_agree_frac <- if (length(dirvec)) mean(dirvec) else NA_real_
  sgn <- unique(na.omit(bulk$sign_agree[bulk$window == WIN_TAG[1] & bulk$outcome == PRIM]))

  h1v <- c(pickf(bulk, "GTEx_WB", WIN_TAG[1], PRIM, "PP.H1"),
           pickf(bulk, "eQTLGen", WIN_TAG[1], PRIM, "PP.H1"))
  h2v <- c(pickf(bulk, "GTEx_WB", WIN_TAG[1], PRIM, "PP.H2"),
           pickf(bulk, "eQTLGen", WIN_TAG[1], PRIM, "PP.H2"))
  h3v <- c(pickf(bulk, "GTEx_WB", WIN_TAG[1], PRIM, "PP.H3"),
           pickf(bulk, "eQTLGen", WIN_TAG[1], PRIM, "PP.H3"))
  h4v <- c(h4_g0, h4_e0)
  h1v <- h1v[!is.na(h1v)]; h2v <- h2v[!is.na(h2v)]
  h3v <- h3v[!is.na(h3v)]; h4v <- h4v[!is.na(h4v)]
  pattern <- if (!length(h4v)) "no_data"
    else if (length(h3v) && all(h3v >= 0.90)) "status message"
    else if (length(h1v) && all(h1v >= 0.80)) "status message"
    else if (any(h4v >= 0.50))                "status message"
    else if (length(h2v) && all(h2v >= 0.80)) "status message"
    else "mixed"
  outcome_sig <- suppressWarnings(min(bulk$p_min_out[bulk$window == WIN_TAG[1] & bulk$outcome == PRIM], na.rm = TRUE))

  n_ge80 <- sum(c(h4_g0, h4_e0) >= H4_HI, na.rm = TRUE)
  n_ge50 <- sum(c(h4_g0, h4_e0) >= H4_LO, na.rm = TRUE)
  n_lt20 <- sum(c(h4_g0, h4_e0) < 0.20, na.rm = TRUE)
  n_avail <- sum(!is.na(c(h4_g0, h4_e0)))
  if (n_avail == 0) {
    status <- "not_assessed"
  } else if (n_ge80 >= 2 && p12_robust != "none" && p12_robust != "NA") {
    status <- "colocalized"
  } else if (n_ge80 >= 2) {
    status <- "colocalized_p12_fragile"
  } else if (n_ge80 == 1 && n_lt20 >= 1) {
    status <- "source_discordant"
  } else if (n_ge80 == 1) {
    status <- "single_source_support"
  } else if (n_ge50 >= 2) {
    status <- "suggestive_both_sources"
  } else if (pattern == "status message") {
    status <- "not_colocalized_independent_signals"
  } else if (pattern == "status message") {
    status <- "no_outcome_signal_in_window"
  } else if (max(c(h4_g0, h4_e0), na.rm = TRUE) < H4_LO) {
    status <- "not_colocalized"
  } else {
    status <- "inconclusive"
  }
  layer_flag <- ""
  if (!is.na(h4_t) && h4_t >= H4_HI && status %in% c("not_colocalized", "source_discordant")) {
    layer_flag <- sprintf("status message", ct_best, h4_t)
  }
  note <- character()
  if (!is.null(GENE_NOTE[[g]])) note <- c(note, GENE_NOTE[[g]])
  if (nsrc < 2) note <- c(note, "status message")
  if (nzchar(layer_flag)) note <- c(note, layer_flag)
  if (length(sgn) == 1 && isFALSE(sgn)) note <- c(note, "status message")
  V[[length(V) + 1]] <- data.frame(
    gene = g, n_bulk_src = nsrc,
    H4_GTEx_100kb_190 = round(h4_g0, 4), H4_eQTLGen_100kb_190 = round(h4_e0, 4),
    H1_GTEx_100kb_190 = round(h1_g0, 4), H1_eQTLGen_100kb_190 = round(h1_e0, 4),
    H3_GTEx_100kb_190 = round(pickf(bulk, "GTEx_WB", WIN_TAG[1], PRIM, "PP.H3"), 4),
    H3_eQTLGen_100kb_190 = round(pickf(bulk, "eQTLGen", WIN_TAG[1], PRIM, "PP.H3"), 4),
    H4_GTEx_100kb_191 = round(h4_g1, 4), H4_eQTLGen_100kb_191 = round(h4_e1, 4),
    coloc_pattern = pattern, outcome_p_min_190 = outcome_sig,
    window_span_190 = win_span,
    p12_GTEx_eQTLGen = p12_range, p12_robust_sources = p12_robust,
    p12_at_1e5_min = round(p12_at_1e5, 4), p12_at_1e6_min = round(p12_min_all, 4),
    H4_TenK10K_max = round(h4_t, 4), TenK10K_best_ctx = ct_best,
    TenK10K_best_window = win_best, n_celltype_H4_ge080 = n_cells_h4hi,
    dir_agree_frac = round(dir_agree_frac, 3),
    coloc_status_v2 = status, note = paste(note, collapse = "；"),
    stringsAsFactors = FALSE)
}
Rsum <- do.call(rbind, V)
Rsum <- Rsum[order(Rsum$coloc_status_v2, Rsum$gene), ]

say("status message", WIN_TAG[1])
print(Rsum[, c("gene","n_bulk_src","H4_GTEx_100kb_190","H4_eQTLGen_100kb_190",
               "H3_GTEx_100kb_190","H3_eQTLGen_100kb_190",
               "H1_GTEx_100kb_190","H1_eQTLGen_100kb_190",
               "coloc_pattern","H4_TenK10K_max","coloc_status_v2")],
      row.names = FALSE, digits = 4)
say("status message")
print(table(Rsum$coloc_pattern))
say("status message")
print(table(Rsum$coloc_status_v2))
say("status message")
for (i in seq_len(nrow(Rsum))) if (nzchar(Rsum$note[i])) say("  %-9s %s", Rsum$gene[i], Rsum$note[i])

say("status message")
old <- tryCatch(read.csv(file.path(OUTD, "2.6gene_direction_flag.csv"), encoding = "utf-8-sig"),
                error = function(e) NULL)
if (!is.null(old)) {
  cmp <- merge(Rsum[, c("gene","coloc_status_v2")],
               old[, c("gene","direction_flag","coloc_status","allow_high_tier_drug")],
               by = "gene", all.x = TRUE)
  print(cmp, row.names = FALSE)
  say("status message"); print(table(cmp$coloc_status))
  say("status message"); print(table(cmp$coloc_status_v2))
}

## ═══════════════════════════════════════════════════════════════════════════════
## ═══════════════════════════════════════════════════════════════════════════════
DIR <- function(x) file.path(OUTD, x)
fwrite(Rall, DIR("2.16panel_cis_coloc_all.csv"))
fwrite(Rsen, DIR("2.16panel_cis_coloc_p12_sensitivity.csv"))
fwrite(Rsum, DIR("2.16panel_cis_coloc_summary.csv"))
save(Rall, Rsen, Rsum, panel, outcomes, file = DIR("2.16panel_cis_coloc.rdata"))
writeLines(log_lines, DIR("2.16panel_cis_coloc_run.log"))
say("\n=== 2.16 done ===")
say("  %s", DIR("2.16panel_cis_coloc_all.csv"))
say("  %s", DIR("2.16panel_cis_coloc_p12_sensitivity.csv"))
say("  %s", DIR("2.16panel_cis_coloc_summary.csv"))
