# 01_L1_cisMR.R
# Layer 1: cell-type-specific cis-Mendelian randomization.
# Inputs : per-cell-type cis-eQTL summary statistics, ageing-outcome GWAS.
# Outputs: cell x gene causal matrix, gene-level FDR table, direction strata.
#
# ═══════════════════════════════════════════════════════════════════════════════
# 2.6mtDNA_CN_panel_cisMR.R
# -------------------------------------------------------------------------------
#
#   harmonise_data(action = 2)  ->  GagnonMR::primary_MR_analysis  ->
#
#   LC_ALL=en_US.UTF-8 "/c/Program Files/R/R-4.5.0/bin/Rscript.exe" \
#       "$(cygpath -w 2.6mtDNA_CN_panel_cisMR.R)" [TXN|all]
# ═══════════════════════════════════════════════════════════════════════════════

rm(list = ls())
suppressPackageStartupMessages({
  library(TwoSampleMR); library(tidyverse); library(data.table)
})
options(stringsAsFactors = FALSE)
set.seed(20260911)

local({
  base_cat <- base::cat
  cat <- function(..., file = "", sep = " ", fill = FALSE, labels = NULL,
                  append = FALSE) {
    base_cat(..., file = file, sep = sep, fill = fill, labels = labels,
             append = append)
    if (identical(file, "")) flush(stdout())
  }
  assign("cat", cat, envir = globalenv())
})

PROJ <- "status message"
MT   <- file.path(PROJ, "status message")
OUTD <- file.path(PROJ, "5.0results")
dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)

PLINK_BIN <- "d:/Program files/plink_win64_20230116/plink.exe"
BFILE     <- "d:/1kg.v3/EUR"
CIS_WIN   <- 1e6
PLEIO_P   <- 1e-5

args <- commandArgs(trailingOnly = TRUE)
GENE_ONLY <- if (length(args) > 0 && args[1] != "all") args else NULL

## ═══════════════════════════════════════════════════════════════════════════════
##    GRCh38: GTEx_V11/GRCh38.100.geneid_ref.rdata
##    GRCh37: 0GRCh37.87.geneidloc_ref.rdata
## ═══════════════════════════════════════════════════════════════════════════════
panel <- tibble::tribble(
  ~gene,      ~ensg,               ~chr, ~hg38_start, ~hg38_end, ~hg37_start, ~hg37_end, ~tlcoloc,
  "TXN",      "ENSG00000136810",   9L,   110243810,   110256507,   113006091,   113018920, TRUE,
  "CAPN15",   "ENSG00000103326",   16L,  527712,      554636,      577717,      604636,    TRUE,
  "PLOD1",    "ENSG00000083444",   1L,   11934205,    11975538,    11994262,    12035595,  TRUE,
  "BACH2",    "ENSG00000112182",   6L,   89926528,    90296908,    90636248,    91006627,  TRUE,
  "NFKB1",    "ENSG00000109320",   4L,   102501331,   102617302,   103422486,   103538459, TRUE,
  "HIVEP3",   "ENSG00000127124",   1L,   41506365,    42035925,    41972036,    42501596,  TRUE,
  "SYNE2",    "ENSG00000054654",   14L,  63761899,    64226433,    64319683,    64693165,  TRUE,
  "MAPKAPK3", "ENSG00000114738",   3L,   50611520,    50649291,    50648951,    50668720,  TRUE,
  "HLA-DRB5", "ENSG00000198502",   6L,   32517353,    32530287,    32485120,    32498064,  FALSE
)
if (!is.null(GENE_ONLY)) {
  panel <- panel %>% dplyr::filter(gene %in% GENE_ONLY)
  if (nrow(panel) == 0) stop("status message", paste(GENE_ONLY, collapse = ","))
}
cat(sprintf("Panel: %d genes -> %s\n\n", nrow(panel), paste(panel$gene, collapse = ", ")))

outcomes <- tibble::tribble(
  ~acc,            ~trait,                            ~N,       ~bytes,
  "GCST90840190",  "mtDNA copy number (adjusted)",    401245,   877655249,
  "GCST90840191",  "Raw mtDNA copy number",           401245,   877626346
)

## ═══════════════════════════════════════════════════════════════════════════════
## ═══════════════════════════════════════════════════════════════════════════════
inv <- list()   # data.frame: src, gene, ctx, exp(I(list))
add_exp <- function(src, gene, ctx, e) {
  if (is.null(e) || nrow(e) == 0) return(invisible(NULL))
  inv[[length(inv) + 1]] <<- data.frame(src = src, gene = gene, ctx = ctx,
                                        stringsAsFactors = FALSE)
  assign("__tmp_exp", e, envir = .GlobalEnv)
  exp_list[[length(exp_list) + 1]] <<- e
  invisible(NULL)
}
exp_list <- list()

## ---- [A] GTEx V11 Whole_Blood ----
for (g in panel$gene) {
  f <- file.path(PROJ, "GTEx_V11/MR_exposure", paste0("Whole_Blood~", g, "_exposure.rdata"))
  if (!file.exists(f)) { cat(sprintf("status message", g)); next }
  e <- new.env(); load(f, envir = e)
  add_exp("GTEx_V11_WholeBlood", g, "Whole_Blood", get("exp", envir = e))
}
cat(sprintf("status message", length(exp_list)))

TENK_DIR <- Sys.getenv("TENK_DIR",
                       unset = file.path(PROJ, "status message"))
TENK_TAG <- Sys.getenv("TENK_TAG", unset = "TenK10K_sc")
cat(sprintf("status message", TENK_DIR, TENK_TAG))
nA <- length(exp_list)
for (g in panel$gene) {
  fs <- list.files(TENK_DIR,
                   pattern = paste0("[~]", g, "_exposure[.]rdata$"), full.names = TRUE)
  for (f in fs) {
    ct <- sub("^.*[/\\\\]", "", f); ct <- sub("[~].*$", "", ct)
    e <- new.env(); load(f, envir = e)
    add_exp(TENK_TAG, g, ct, get("exp", envir = e))
  }
}
cat(sprintf("status message", length(exp_list) - nA))

nB <- length(exp_list)
for (i in seq_len(nrow(panel))) {
  p <- panel[i, ]
  f <- file.path(PROJ, "status message",
                 paste0(p$ensg, "_exposure.rdata"))
  if (!file.exists(f)) { cat(sprintf("status message", p$gene)); next }
  e <- new.env(); load(f, envir = e); x <- get("exp", envir = e)
  n0 <- nrow(x)
  ch <- as.integer(as.character(x$chr.exposure))
  cis_lo <- p$hg37_start - CIS_WIN; cis_hi <- p$hg37_end + CIS_WIN
  keep <- !is.na(ch) & ch == p$chr & x$pos.exposure >= cis_lo & x$pos.exposure <= cis_hi
  x <- x[keep, , drop = FALSE]
  cat(sprintf("status message",
              p$gene, n0, nrow(x), p$chr, format(cis_lo, big.mark = ","),
              format(cis_hi, big.mark = ",")))
  add_exp("eQTLGen", p$gene, "whole_blood", x)
}
cat(sprintf("status message", length(exp_list) - nB))

names(exp_list) <- paste(inv_src <- vapply(inv, `[[`, "", "src"),
                         vapply(inv, `[[`, "", "gene"),
                         vapply(inv, `[[`, "", "ctx"), sep = "|")
inv <- do.call(rbind, inv)
inv$key <- names(exp_list)

chk_src <- vapply(exp_list, function(e) as.character(e$exposure[1]), "")
srcs <- sort(unique(inv$src))
cat("status message")
for (s in srcs) {
  idx <- which(inv$src == s)
  n_eq <- 0; n_tot <- 0; z_bad <- 0
  for (i in idx) {
    e <- exp_list[[i]]
    if (!all(c("beta.exposure", "eaf.exposure") %in% names(e))) next
    n_tot <- n_tot + 1
    if (isTRUE(all.equal(e$beta.exposure, e$eaf.exposure))) n_eq <- n_eq + 1
    ok <- !is.na(e$se.exposure) & e$se.exposure > 0 & !is.na(e$pval.exposure) & e$pval.exposure > 0
    if (any(ok)) {
      z_b <- abs(e$beta.exposure[ok] / e$se.exposure[ok])
      z_p <- abs(qnorm(pmin(e$pval.exposure[ok] / 2, 0.4999)))
      if (mean(abs(z_b - z_p) / pmax(z_p, 1e-6) > 0.5) > 0.5) z_bad <- z_bad + 1
    }
  }
  frac <- if (n_tot > 0) n_eq / n_tot else NA_real_
  flag <- (!is.na(frac) && frac > 0.9) || (n_tot > 0 && z_bad / n_tot > 0.5)
  cat(sprintf("status message",
              s, n_tot, n_eq, n_tot, 100 * frac, z_bad,
              if (flag) "status message" else "status message"))
  if (flag) warning(sprintf("status message", s))
}
cat("\n")

cat(sprintf("status message", length(exp_list)))

snp_needed <- unique(unlist(lapply(exp_list, function(x) x$SNP)))
cat(sprintf("status message", length(snp_needed)))

## ═══════════════════════════════════════════════════════════════════════════════
## ═══════════════════════════════════════════════════════════════════════════════
TXN_WIN_LO <- 110200000; TXN_WIN_HI <- 110320000   # hg38, TXN ± 100 kb
GWAS_URL_BASE <- paste0("https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/",
                        "GCST90840001-GCST90841000")
SSF_COLS <- c("chromosome", "base_pair_location", "effect_allele", "other_allele",
              "beta", "standard_error", "effect_allele_frequency", "p_value",
              "variant_id", "rsid", "n", "hm_coordinate_conversion", "hm_code")

REG_PAD <- 1.05e6
regions <- data.frame(chr   = panel$chr,
                      start = pmax(1, panel$hg38_start - REG_PAD),
                      end   = panel$hg38_end + REG_PAD,
                      tag   = panel$gene, stringsAsFactors = FALSE)
regions <- rbind(regions, data.frame(chr = 9L, start = TXN_WIN_LO,
                                     end = TXN_WIN_HI, tag = "TXN_window"))
regions <- regions[!duplicated(paste(regions$chr, regions$start, regions$end)), ]
cat(sprintf("status message",
            nrow(regions), sum(regions$end - regions$start) / 1e6))

read_outcome_local <- function(acc, trait, N) {
  f <- file.path(MT, acc, paste0(acc, ".h.tsv.gz"))
  if (!file.exists(f)) return(NULL)
  cols <- c("chromosome", "base_pair_location", "effect_allele", "other_allele",
            "beta", "standard_error", "effect_allele_frequency", "p_value", "rsid")
  dt <- tryCatch(fread(f, select = cols, data.table = FALSE,
                       integer64 = "numeric", nThread = max(1, parallel::detectCores() - 2)),
                 error = function(e) { cat("status message", acc, conditionMessage(e), "\n"); NULL })
  if (is.null(dt)) return(NULL)
  cat(sprintf("status message", acc, format(nrow(dt), big.mark = ",")))
  is_txn_win <- dt$chromosome == 9 & dt$base_pair_location >= TXN_WIN_LO &
    dt$base_pair_location <= TXN_WIN_HI
  keep <- (dt$rsid %in% snp_needed) | is_txn_win
  sub  <- dt[keep, , drop = FALSE]
  cat(sprintf("status message", acc,
              format(nrow(sub), big.mark = ","), format(sum(is_txn_win), big.mark = ",")))
  rm(dt); gc(verbose = FALSE)
  sub
}

read_outcome_remote <- function(acc, trait, N) {
  url <- paste0(GWAS_URL_BASE, "/", acc, "/harmonised/", acc, ".h.tsv.gz")
  tbx <- tryCatch(Rsamtools::TabixFile(url), error = function(e) NULL)
  if (is.null(tbx)) { cat("status message", url, "\n"); return(NULL) }
  pieces <- list(); nrec <- 0
  for (i in seq_len(nrow(regions))) {
    gr <- GenomicRanges::GRanges(as.character(regions$chr[i]),
                                 IRanges::IRanges(regions$start[i], regions$end[i]))
    r <- tryCatch(Rsamtools::scanTabix(tbx, param = gr), error = function(e) NULL)
    if (is.null(r)) { cat(sprintf("status message", regions$tag[i])); next }
    ln <- unlist(r)
    if (length(ln) == 0) next
    d <- tryCatch(fread(text = paste(ln, collapse = "\n"), sep = "\t", header = FALSE,
                        fill = TRUE, data.table = FALSE, colClasses = "character"),
                  error = function(e) NULL)
    if (is.null(d) || nrow(d) == 0) next
    names(d)[seq_len(min(ncol(d), length(SSF_COLS)))] <-
      SSF_COLS[seq_len(min(ncol(d), length(SSF_COLS)))]
    pieces[[length(pieces) + 1]] <- d
    nrec <- nrec + nrow(d)
    cat(sprintf("status message", regions$tag[i], regions$chr[i],
                format(regions$start[i], big.mark = ","),
                format(regions$end[i], big.mark = ","), nrow(d)))
  }
  if (length(pieces) == 0) return(NULL)
  d <- bind_rows(pieces)
  for (cc in c("base_pair_location", "beta", "standard_error",
               "effect_allele_frequency", "p_value", "chromosome"))
    d[[cc]] <- suppressWarnings(as.numeric(d[[cc]]))
  d <- d[!is.na(d$base_pair_location) & !is.na(d$beta) & !is.na(d$p_value), , drop = FALSE]
  cat(sprintf("status message", acc, format(nrec, big.mark = ",")))
  d
}

finalize_outcome <- function(sub, acc, trait, N) {
  if (is.null(sub) || nrow(sub) == 0) return(NULL)
  sub$variant <- paste(sub$chromosome, sub$base_pair_location,
                       sub$other_allele, sub$effect_allele, sep = ":")
  sub$SNPKEY <- ifelse(grepl("^rs", sub$rsid), sub$rsid, sub$variant)
  sub <- sub[!duplicated(sub$SNPKEY), , drop = FALSE]
  sub$samplesize <- N
  out <- TwoSampleMR::format_data(
    sub, type = "outcome",
    snp_col = "SNPKEY", beta_col = "beta", se_col = "standard_error",
    eaf_col = "effect_allele_frequency", effect_allele_col = "effect_allele",
    other_allele_col = "other_allele", pval_col = "p_value",
    chr_col = "chromosome", pos_col = "base_pair_location",
    samplesize_col = "samplesize")
  out$samplesize.outcome <- N
  out$outcome    <- trait
  out$id.outcome <- acc
  attr(out, "txn_window") <- sub[sub$chromosome == 9 &
                                   sub$base_pair_location >= TXN_WIN_LO &
                                   sub$base_pair_location <= TXN_WIN_HI, , drop = FALSE]
  out
}

FORCE_REMOTE <- ("--remote" %in% args) || identical(Sys.getenv("FORCE_REMOTE"), "1")
read_outcome <- function(acc, trait, N, bytes) {
  sub <- NULL; how <- "remote"
  if (!FORCE_REMOTE) {
    f <- file.path(MT, acc, paste0(acc, ".h.tsv.gz"))
    if (file.exists(f) && file.size(f) >= bytes) {
      sub <- read_outcome_local(acc, trait, N); how <- "local"
    } else if (file.exists(f)) {
      cat(sprintf("status message",
                  acc, file.size(f) / 1048576, bytes / 1048576))
    }
  }
  if (is.null(sub)) { sub <- read_outcome_remote(acc, trait, N); how <- "remote" }
  o <- finalize_outcome(sub, acc, trait, N)
  if (!is.null(o)) cat(sprintf("status message",
                               acc, how, format(nrow(o), big.mark = ",")))
  o
}

out_list <- list()
for (i in seq_len(nrow(outcomes))) {
  o <- read_outcome(outcomes$acc[i], outcomes$trait[i],
                    outcomes$N[i], outcomes$bytes[i])
  if (!is.null(o)) out_list[[outcomes$acc[i]]] <- o
}
if (length(out_list) == 0) stop("status message")
cat(sprintf("status message", paste(names(out_list), collapse = ", ")))

## ═══════════════════════════════════════════════════════════════════════════════
## ═══════════════════════════════════════════════════════════════════════════════
run_pair <- function(exp, out, p) {   # p: list(src, gene, ctx, acc, pleio)
  if (p$pleio == "strict") {
    bad <- out$SNP[out$pval.outcome < PLEIO_P]
    exp <- exp[!(exp$SNP %in% bad), , drop = FALSE]
  }
  o <- out[match(exp$SNP, out$SNP), , drop = FALSE]
  ok <- !is.na(o$SNP)
  exp <- exp[ok, , drop = FALSE]; o <- o[ok, , drop = FALSE]
  if (nrow(exp) < 1) return(NULL)

  dat <- tryCatch(TwoSampleMR::harmonise_data(exp, o, action = 2),
                  error = function(e) NULL)
  if (is.null(dat)) return(NULL)
  dat <- subset(dat, dat$mr_keep)
  if (nrow(dat) < 1) return(NULL)

  if (nrow(dat) == 1) {
    res <- tryCatch(TwoSampleMR::mr(dat, method_list = "mr_wald_ratio"),
                    error = function(e) NULL)
  } else {
    res <- tryCatch(GagnonMR::primary_MR_analysis(dat = dat), error = function(e) NULL)
    if (is.null(res)) res <- tryCatch(TwoSampleMR::mr(dat), error = function(e) NULL)
  }
  if (is.null(res) || nrow(res) == 0) return(NULL)

  het   <- if (nrow(dat) >= 3) tryCatch(TwoSampleMR::mr_heterogeneity(dat, method_list = "mr_ivw"), error = function(e) NULL) else NULL
  pleio <- if (nrow(dat) >= 3) tryCatch(TwoSampleMR::mr_pleiotropy_test(dat), error = function(e) NULL) else NULL
  dir_t <- tryCatch(TwoSampleMR::directionality_test(dat), error = function(e) NULL)
  if (!is.null(dir_t) && nrow(dir_t) > 0) {
    res$steiger_correct <- dir_t$correct_causal_direction[1]
    res$steiger_pval    <- dir_t$steiger_pval[1]
  }
  res$het_Qval   <- if (!is.null(het)   && nrow(het)   > 0) het$Q_pval[1]   else NA
  res$pleio_pval <- if (!is.null(pleio) && nrow(pleio) > 0) pleio$pval[1]  else NA
  res$het_Qdf    <- if (!is.null(het)   && nrow(het)   > 0) het$Q_df[1]    else NA

  res$nIV_cis    <- nrow(exp)
  res$nIV_used   <- nrow(dat)
  res$F_mean     <- mean(exp$fval, na.rm = TRUE)
  res$F_min      <- suppressWarnings(min(exp$fval, na.rm = TRUE))
  res$beta_exp_mean <- mean(exp$beta.exposure, na.rm = TRUE)
  res$IV_list    <- paste(dat$SNP, collapse = ";")
  res$IV_pos     <- paste(dat$pos.exposure, collapse = ";")
  res
}

AllRes <- list(); k <- 0
for (acc in names(out_list)) {
  out <- out_list[[acc]]
  for (key in names(exp_list)) {
    meta <- inv[inv$key == key, ]
    exp0 <- exp_list[[key]]
    for (pleio in c("full", "strict")) {
      r <- run_pair(exp0, out, list(src = meta$src, gene = meta$gene,
                                    ctx = meta$ctx, acc = acc, pleio = pleio))
      if (is.null(r)) next
      k <- k + 1
      AllRes[[k]] <- cbind(
        data.frame(src = meta$src, gene = meta$gene, ctx = meta$ctx,
                   acc = acc, trait = outcomes$trait[outcomes$acc == acc],
                   pleio_filter = pleio, stringsAsFactors = FALSE),
        as.data.frame(r))
    }
  }
  cat(sprintf("status message", acc, k))
}
if (k == 0) stop("status message")
AllRes <- bind_rows(AllRes)
AllRes$FDR      <- p.adjust(AllRes$pval, method = "BH")
AllRes$Bonferroni <- p.adjust(AllRes$pval, method = "bonferroni")
cat(sprintf("status message", nrow(AllRes)))

ivw <- AllRes %>% dplyr::filter(grepl("[Ii]nverse variance weighted|Wald ratio", method))
ivw <- ivw %>% dplyr::mutate(
  OR = exp(b),
  OR_lo = exp(b - 1.96 * se),
  OR_hi = exp(b + 1.96 * se),
  IV_dist_to_gene = NA_real_
)
fwrite(AllRes, file.path(OUTD, "2.6mtDNA_CN_cisMR_allmethods.csv"))
fwrite(ivw,    file.path(OUTD, "2.6mtDNA_CN_cisMR_IVW.csv"))
save(AllRes, ivw, panel, inv, file = file.path(OUTD, "2.6mtDNA_CN_cisMR.rdata"))

## ═══════════════════════════════════════════════════════════════════════════════
## ═══════════════════════════════════════════════════════════════════════════════
cat("status message")
best <- ivw %>%
  dplyr::filter(pleio_filter == "full", acc == "GCST90840190") %>%
  dplyr::group_by(src, gene) %>%
  dplyr::slice_min(pval, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(pval)
print(as.data.frame(best[, c("src", "gene", "ctx", "nIV_used", "method", "b", "se",
                             "pval", "FDR", "steiger_correct")]), row.names = FALSE)

## ═══════════════════════════════════════════════════════════════════════════════
## ═══════════════════════════════════════════════════════════════════════════════
cat("\n\n════════════════════════════════════════════════════════════════════\n")
cat("status message")
cat("════════════════════════════════════════════════════════════════════\n")
LEAD_POS <- 110256475

loc_all <- list()
for (acc in names(out_list)) {
  tw <- attr(out_list[[acc]], "txn_window")
  if (is.null(tw) || nrow(tw) == 0) next
  tw <- tw[order(tw$p_value), ]
  loc_all[[acc]] <- cbind(acc = acc, tw)
}
if (length(loc_all) > 0) {
  loc <- bind_rows(loc_all)
  fwrite(loc, file.path(OUTD, "2.6TXN_locus_outcome_signals.csv"))
  cat(sprintf("status message",
              format(TXN_WIN_LO, big.mark = ","), format(TXN_WIN_HI, big.mark = ","), nrow(loc)))
  top <- loc %>% dplyr::filter(acc == names(out_list)[1]) %>%
    dplyr::arrange(p_value) %>% head(10)
  print(as.data.frame(top[, c("variant", "rsid", "effect_allele", "other_allele",
                              "beta", "standard_error", "effect_allele_frequency",
                              "p_value")]), row.names = FALSE)
  lead_row <- loc %>% dplyr::filter(acc == names(out_list)[1]) %>%
    dplyr::filter(abs(base_pair_location - LEAD_POS) < 1) %>% head(1)
  if (nrow(lead_row) > 0) {
    cat(sprintf("status message",
                lead_row$rsid[1], lead_row$variant[1]))
    cat(sprintf("status message",
                lead_row$beta[1], lead_row$standard_error[1], lead_row$p_value[1]))
  }
  in_gene <- loc %>% dplyr::filter(acc == names(out_list)[1]) %>%
    dplyr::filter(base_pair_location >= 110243810 & base_pair_location <= 110256507) %>%
    dplyr::arrange(p_value) %>% head(5)
  cat("status message")
  print(as.data.frame(in_gene[, c("variant", "beta", "p_value")]), row.names = FALSE)
  save(loc, file = file.path(OUTD, "2.6TXN_locus_outcome_signals.rdata"))
}

cat("status message")
txn_keys <- grep("[|]TXN[|]", names(exp_list), value = TRUE)
TXN_ROW  <- panel[panel$gene == "TXN", ]
TXN_OFF  <- TXN_ROW$hg37_start - TXN_ROW$hg38_start
rows <- list()
for (key in txn_keys) {
  e <- exp_list[[key]]
  src <- sub("[|].*$", "", key)
  is37 <- grepl("eQTLGen", src, ignore.case = TRUE)
  pos_use <- if (is37) e$pos.exposure - TXN_OFF else e$pos.exposure
  for (acc in names(out_list)) {
    o <- out_list[[acc]][match(e$SNP, out_list[[acc]]$SNP), , drop = FALSE]
    rows[[length(rows) + 1]] <- data.frame(
      src = src, ctx = sub("^.*[|]", "", key),
      acc = acc, SNP = e$SNP,
      build_source = if (is37) "GRCh37" else "GRCh38",
      pos_source = e$pos.exposure,
      pos_hg38 = pos_use,
      dist_to_lead_kb = round((pos_use - LEAD_POS) / 1000, 2),
      beta_eQTL = e$beta.exposure, p_eQTL = e$pval.exposure, F_eQTL = e$fval,
      ea = e$effect_allele.exposure, oa = e$other_allele.exposure,
      beta_mtCN = o$beta.outcome, p_mtCN = o$pval.outcome,
      ea_out = o$effect_allele.outcome, oa_out = o$other_allele.outcome)
  }
}
txn_iv <- bind_rows(rows)
fwrite(txn_iv, file.path(OUTD, "2.6TXN_cis_eQTL_IVs_vs_mtCN.csv"))
print(as.data.frame(txn_iv[, c("src", "ctx", "acc", "SNP", "build_source", "pos_hg38",
                               "dist_to_lead_kb", "beta_eQTL", "p_eQTL",
                               "beta_mtCN", "p_mtCN")]), row.names = FALSE)

lead_rs <- if (exists("lead_row") && nrow(lead_row) > 0 && grepl("^rs", lead_row$rsid[1]))
  lead_row$rsid[1] else NA_character_
ld_out <- NULL
if (!is.na(lead_rs) && file.exists(PLINK_BIN) && file.exists(paste0(BFILE, ".bed"))) {
  cat(sprintf("status message", lead_rs))
  ld_res <- list()
  for (s in unique(txn_iv$SNP)) {
    if (identical(s, lead_rs)) {
      ld_res[[length(ld_res) + 1]] <- data.frame(lead_snp = lead_rs, iv_snp = s,
                                                 r2 = 1, Dprime = 1, in_ref = TRUE)
      next
    }
    o <- tryCatch(
      system2(PLINK_BIN,
              args   = c("--bfile", BFILE, "--ld", lead_rs, s,
                         "--out", file.path(tempdir(), "plink_ld")),
              stdout = TRUE, stderr = TRUE),
      error = function(e) paste("PLINK_ERR:", conditionMessage(e)))
    txt <- paste(o, collapse = "\n")
    r2 <- regmatches(txt, regexpr("R-sq[ ]*=[ ]*[0-9.eE+-]+", txt))
    r2 <- if (length(r2) > 0) as.numeric(sub("^.*=[ ]*", "", r2[1])) else NA_real_
    d  <- regmatches(txt, regexpr("D'[ ]*=[ ]*[0-9.eE+-]+", txt))
    d  <- if (length(d) > 0) as.numeric(sub("^.*=[ ]*", "", d[1])) else NA_real_
    ld_res[[length(ld_res) + 1]] <- data.frame(lead_snp = lead_rs, iv_snp = s,
                                               r2 = r2, Dprime = d, in_ref = !is.na(r2))
  }
  ld_out <- bind_rows(ld_res) %>% dplyr::arrange(desc(r2))
  fwrite(ld_out, file.path(OUTD, "2.6TXN_LD_lead_vs_IV.csv"))
  print(as.data.frame(ld_out), row.names = FALSE)
} else {
  cat(sprintf("status message",
              lead_rs, file.exists(PLINK_BIN) && file.exists(paste0(BFILE, ".bed"))))
}

cat("\n=== 2.6mtDNA_CN_panel_cisMR.R done ===\n")
