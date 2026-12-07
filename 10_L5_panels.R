# 10_L5_panels.R
# Figure 5 and Figure 6 panels: criterion shift, per-SNP funnel, direction-drug
# gate, drug tier, PheWAS safety grade, PheWAS forest, PheWAS domain.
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

OUTD  <- "C:/aging_proj"                 # PDF/SVG
PNGD  <- "C:/aging_proj/5.0results"      # ⭐ PNG
DIR   <- "C:/aging_proj/5.0results"
BASE  <- 9

C_SAFE  <- MUTED[["teal"]]
C_WARN  <- MUTED[["ochre"]]
C_BAD   <- MUTED[["rose"]]
C_NS    <- MUTED[["sand"]]
C_LOCK  <- NEUTRAL[["grey5"]]
C_TEXT  <- NEUTRAL[["ink"]]

stopifnot(is.function(save_split), is.function(theme_aging))

# ------------------------------------------------------------
# ------------------------------------------------------------
sf   <- fread(file.path(DIR, "PheWAS_8panel_safety_profile.csv"))
ph   <- fread(file.path(DIR, "PheWAS_8panel_all.csv"))
dt   <- fread(file.path(DIR, "P0_drug_tier_by_gene.csv"))
flg  <- fread(file.path(DIR, "2.6gene_direction_flag.csv"))

gate <- fread(file.path(DIR, "L5_gate_topsnp_by_gene.csv"))
stopifnot(all(c("gene", "gate1", "gate2", "both", "top_snp_H4") %in% names(gate)))
cat("status message", sum(gate$both == "PASS"), "/", nrow(gate),
    "status message", paste(gate[both == "PASS", gene], collapse = ", "), ")\n", sep = "")
flg[, allow_high_tier_drug := NULL]
flg[, blocking_reason := NULL]
flg <- merge(flg, gate[, .(gene, gate1, gate2, allow_high_tier_drug = (both == "PASS"),
                           top_snp_PP_H4 = top_snp_H4)],
             by = "gene", all.x = TRUE)
flg[is.na(allow_high_tier_drug), allow_high_tier_drug := FALSE]
flg[, blocking_reason := fifelse(allow_high_tier_drug, "",
         paste0("gate", fifelse(gate1 == "fail", "1", ""),
                fifelse(gate2 == "fail", "2", ""), "_fail"))]

cat("[1] reading: safety", nrow(sf), "| PheWAS", nrow(ph), "| drug", nrow(dt),
    "| flag", nrow(flg), "\n")

gord_safe <- c("TXN", "CAPN15", "PLOD1", "BACH2", "SYNE2", "NFKB1", "HIVEP3", "HLA-DRB5")
gord9     <- c("TXN", "CAPN15", "PLOD1", "BACH2", "SYNE2", "NFKB1", "HIVEP3",
               "MAPKAPK3", "HLA-DRB5")

ph[, pval_num := suppressWarnings(as.numeric(gsub('"', "", pval)))]
ph[, FDR_num  := suppressWarnings(as.numeric(gsub('"', "", FDR)))]
ph[, BFR_num  := suppressWarnings(as.numeric(gsub('"', "", BFR)))]
cnt <- ph[, .(n_tested = sum(!is.na(BFR_num)),
              n_nom    = sum(pval_num < 0.05, na.rm = TRUE),
              n_fdr    = sum(FDR_num  < 0.05, na.rm = TRUE),
              n_bfr    = sum(BFR_num  < 0.05, na.rm = TRUE),
              n_strict = sum(FDR_num  < 0.05 & BFR_num < 0.05, na.rm = TRUE)),
          by = exposure]
setnames(cnt, "exposure", "Gene")
cnt <- merge(cnt, sf[, .(Gene, safety_grade)], by = "Gene", all.x = TRUE)

chk <- merge(cnt[, .(Gene, n_nom, n_fdr)],
             sf[, .(Gene, n_nominal, n_FDR)], by = "Gene")
chk[, d_nom := n_nom - n_nominal][, d_fdr := n_fdr - n_FDR]
if (any(chk$d_nom != 0 | chk$d_fdr != 0)) {
  cat("status message"); print(chk[d_nom != 0 | d_fdr != 0])
} else {
  cat("status message")
}

# ------------------------------------------------------------
# ------------------------------------------------------------
p1d <- melt(cnt[Gene %in% gord_safe,
                .(Gene, safety_grade, n_tested,
                  `p < 0.05` = n_nom, `FDR < 0.05` = n_fdr, `BFR < 0.05` = n_bfr)],
            id.vars = c("Gene", "safety_grade", "n_tested"),
            variable.name = "thr", value.name = "n")
p1d[, thr := factor(thr, levels = c("p < 0.05", "FDR < 0.05", "BFR < 0.05"))]
p1d[, Gene := factor(Gene, levels = gord_safe)]
p1d[, pct  := n / n_tested]
GRADE_COL <- c(moderate = C_SAFE, caution = C_WARN)

THR_LAB <- c("p < 0.05"   = "Nominal p < 0.05",
             "FDR < 0.05" = "FDR < 0.05 (BH)",
             "BFR < 0.05" = "Bonferroni < 0.05")

p1 <- ggplot(p1d, aes(n, Gene, fill = safety_grade, alpha = thr)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.70,
           colour = NEUTRAL[["grey4"]], linewidth = 0.22) +
  geom_text(data = p1d[thr != "p < 0.05"],
            aes(label = n), position = position_dodge(width = 0.78),
            hjust = -0.20, size = 2.35, colour = C_TEXT, show.legend = FALSE) +
  scale_fill_manual(values = GRADE_COL, name = "PheWAS safety grade",
                    breaks = c("moderate", "caution"),
                    labels = c("moderate", "caution")) +
  scale_alpha_manual(values = c(`p < 0.05` = 0.18, `FDR < 0.05` = 0.55,
                                `BFR < 0.05` = 1.0),
                     name = "Significance", breaks = names(THR_LAB),
                     labels = unname(THR_LAB), drop = FALSE) +
  scale_x_continuous(limits = c(0, 1450), expand = expansion(0)) +
  labs(x = paste0("Number of significant PheWAS outcomes (of ",
                  format(cnt[Gene == "HLA-DRB5", n_tested], big.mark = ","), " tested)"),
       y = NULL,
       title = "PheWAS safety profile across the eight-gene panel",
       subtitle = paste0("FinnGen R11, ", format(cnt[Gene == "HLA-DRB5", n_tested],
                         big.mark = ","),
                         " outcomes per gene; cis-MR estimates against all outcomes.\n",
                         "Higher bar = more off-target effects = lower safety grade. ",
                         "TXN and CAPN15 are the only 'moderate' genes.")) +
  theme_aging(grid = "x", base_size = BASE) +
  theme(axis.text.y = element_text(face = "bold", size = 8.2),
        legend.key.size = unit(11, "pt"),
        legend.text = element_text(size = 6.8),
        legend.title = element_text(size = 7.2),
        plot.title = element_text(size = 12.2, face = "bold"),
        plot.subtitle = element_text(size = 7.0, lineheight = 1.2),
        legend.position = "right")

# ------------------------------------------------------------
# ------------------------------------------------------------
df <- flg[gene %in% gord9,
          .(gene, direction_flag, coloc_status, allow = allow_high_tier_drug,
            n_src_sig, g1 = gate1, g2 = gate2)]
df[, gene := factor(gene, levels = rev(gord9))]

DIR_ORD <- c("stable", "celltype_dependent", "conflict", "undetermined")
DIR_COL <- c(stable = C_SAFE, celltype_dependent = C_NS,
             conflict = C_WARN, undetermined = NEUTRAL[["grey6"]])

df[, dir_lab := factor(direction_flag, levels = DIR_ORD)]
df[, allow_lab := factor(ifelse(allow, "unlocked", "blocked"),
                         levels = c("blocked", "unlocked"))]
df[, gate_dir   := fifelse(g1 == "PASS", "pass", "fail")]
df[, gate_coloc := fifelse(g2 == "PASS", "pass", "fail")]
df[, unlocked   := allow]

g2 <- ggplot(df, aes(x = 1, y = gene)) +
  geom_tile(aes(fill = direction_flag), width = 0.94, height = 0.86,
            colour = "white", linewidth = 0.9) +
  geom_point(aes(x = 2.35), shape = 21, size = 4.6, stroke = 0.7,
             colour = "white",
             fill = ifelse(df$gate_dir == "pass", C_SAFE, C_WARN)) +
  geom_point(aes(x = 3.55), shape = 21, size = 4.6, stroke = 0.7,
             colour = "white",
             fill = ifelse(df$gate_coloc == "pass", C_SAFE, C_BAD)) +
  geom_point(aes(x = 4.9), shape = 21, size = 4.9, stroke = 0.8,
             colour = "white",
             fill = ifelse(df$unlocked, C_SAFE, C_LOCK)) +
  geom_text(aes(x = 1, label = direction_flag), size = 2.5, colour = C_TEXT) +
  geom_text(aes(x = 2.35, label = ifelse(gate_dir == "pass", "stable", "unstable")),
            size = 2.15, colour = NEUTRAL[["mut"]], vjust = 1.95) +
  geom_text(aes(x = 3.55, label = ifelse(gate_coloc == "pass", "passed", "failed")),
            size = 2.15, colour = NEUTRAL[["mut"]], vjust = 1.95) +
  geom_text(aes(x = 4.9, label = ifelse(unlocked, "unlocked", "locked")),
            size = 2.15, colour = NEUTRAL[["mut"]], vjust = 1.95) +
  annotate("text", x = c(1, 2.35, 3.55, 4.9), y = length(gord9) + 0.95,
           label = c("Direction\nflag", "Gate 1\nsign\nstability",
                     "Gate 2\ntop-SNP\nPP.H4", "High-tier\ndrug"),
           size = 2.6, fontface = "bold", colour = C_TEXT, lineheight = 1.05) +
  scale_fill_manual(values = DIR_COL, name = NULL,
                    breaks = DIR_ORD, drop = FALSE) +
  scale_x_continuous(limits = c(0.45, 5.45), expand = expansion(0)) +
  scale_y_discrete(expand = expansion(add = c(0.75, 1.35))) +
  labs(x = NULL, y = NULL,
       title = "Direction strata and the two-gate drug unlock",
       subtitle = paste0("Gate 1 (direction stability) passed by ", sum(df$gate_dir == "pass"),
                         " of ", nrow(df), " genes shown; Gate 2 (best top-SNP PP.H4 >= 0.80) passed by ",
                         sum(df$gate_coloc == "pass"), ".\n",
                         "=> allow_high_tier_drug = TRUE for ",
                         sum(df$unlocked), " genes (",
                         paste(df[unlocked == TRUE][order(gene), as.character(gene)],
                               collapse = ", "), ").")) +
  theme_aging(grid = "none", base_size = BASE) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_blank(),
        axis.text.y = element_text(face = "bold", size = 8.2),
        legend.position = "bottom",
        legend.text = element_text(size = 6.9),
        legend.key.size = unit(11, "pt"),
        plot.title = element_text(size = 12.2, face = "bold"),
        plot.subtitle = element_text(size = 7.0, lineheight = 1.2),
        plot.margin = margin(4, 6, 2, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------
AGING_KW <- paste0("alzheimer|dementia|macular|osteoporosis|cataract|frail|",
                   "telomere|age-related|aging|hearing loss|visual impairment|",
                   "sarcopenia|parkinson")
ph[, outcome_clean := gsub('"', "", outcome)]

okg <- flg[coloc_status %in% c("no_outcome_signal_in_window", "suggestive_both_sources",
                               "source_discordant"), gene]
cat("status message", paste(okg, collapse = ", "), "\n")

f3 <- ph[exposure %in% okg & grepl(AGING_KW, outcome_clean, ignore.case = TRUE) &
           FDR_num < 0.05]
f3 <- f3[order(FDR_num)][, .SD[1], by = .(exposure, outcome_clean)]
f3 <- f3[order(FDR_num)][1:min(28, .N)]
f3[, or_num := as.numeric(gsub('"', "", or))]
f3[, lo := as.numeric(gsub('"', "", or_lci95))]
f3[, hi := as.numeric(gsub('"', "", or_uci95))]
f3[, sig := ifelse(BFR_num < 0.05, "BFR<0.05", "FDR<0.05")]
f3[, lab := ifelse(nchar(outcome_clean) > 46,
                   paste0(substr(outcome_clean, 1, 44), "..."), outcome_clean)]
f3[, lab := factor(lab, levels = rev(unique(lab[order(FDR_num)])))]

GENE_COL9 <- GENE_COLOR
GENE_COL9[["MAPKAPK3"]] <- MUTED[["sand"]]
present_g <- sort(unique(f3$exposure))
f3[, gene := factor(exposure, levels = names(GENE_COL9))]

p3 <- ggplot(f3, aes(or_num, lab)) +
  geom_vline(xintercept = 1, colour = NEUTRAL[["grey5"]], linewidth = 0.4,
             linetype = "22") +
  geom_errorbarh(aes(xmin = lo, xmax = hi, colour = exposure), height = 0.0,
                 linewidth = 0.55) +
  geom_point(aes(colour = exposure, shape = sig), size = 2.5, stroke = 0.3) +
  scale_colour_manual(values = GENE_COL9[present_g], name = "Gene",
                      breaks = present_g) +
  scale_shape_manual(values = c(`BFR<0.05` = 16, `FDR<0.05` = 1),
                     name = "Significance") +
  scale_x_log10(breaks = c(0.5, 1, 2, 4, 8),
                labels = c("0.5", "1", "2", "4", "8")) +
  labs(x = "OR per 1-SD genetically predicted expression (95% CI, log scale)",
       y = NULL,
       title = "Ageing-related PheWAS outcomes in genes without coloc evidence against",
       subtitle = paste0("FinnGen R11. Genes whose coloc status is not ",
                         "'not_colocalized': ", paste(okg, collapse = ", "), ".\n",
                         "Shown: ", length(present_g), " of these genes had >=1 ",
                         "FDR-significant ageing-related outcome ",
                         "(absent: ", paste(setdiff(okg, present_g), collapse = ", "),
                         ").\nLines crossing 1 are FDR-significant but directionally ",
                         "ambiguous. Filled = also Bonferroni-significant.")) +
  theme_aging(grid = "x", base_size = BASE) +
  theme(axis.text.y = element_text(size = 6.2),
        legend.key.size = unit(10, "pt"),
        legend.text = element_text(size = 6.4),
        legend.title = element_text(size = 6.9),
        plot.title = element_text(size = 11.3, face = "bold"),
        plot.subtitle = element_text(size = 6.7, lineheight = 1.18))

# ------------------------------------------------------------
# ------------------------------------------------------------
d4 <- dt[gene_name %in% gord9]
d4l <- melt(d4[, .(gene_name, Tier1 = n_tier1, Tier2 = n_tier2, Tier3 = n_tier3)],
            id.vars = "gene_name", variable.name = "tier", value.name = "n")
d4l[, gene_name := factor(gene_name, levels = rev(gord9[gord9 %in% dt$gene_name]))]
d4l[, tier := factor(tier, levels = c("Tier3", "Tier2", "Tier1"))]
TIER_COL <- c(Tier1 = C_SAFE, Tier2 = MUTED[["moss"]], Tier3 = C_NS)

d4l[, drug_txt := ""]
for (i in seq_len(nrow(d4))) {
  g <- d4$gene_name[i]
  if (nzchar(d4$drugs_tier1[i]))
    d4l[gene_name == g & tier == "Tier1", drug_txt := d4$drugs_tier1[i]]
  if (nzchar(d4$drugs_tier2[i]))
    d4l[gene_name == g & tier == "Tier2", drug_txt := d4$drugs_tier2[i]]
}

p4 <- ggplot(d4l, aes(n, gene_name, fill = tier)) +
  geom_col(position = position_stack(reverse = TRUE), width = 0.6,
           colour = "white", linewidth = 0.35) +
  geom_text(aes(label = ifelse(n > 0, n, "")),
            position = position_stack(vjust = 0.5, reverse = TRUE),
            size = 2.3, colour = "white", fontface = "bold") +
  geom_text(data = d4l[drug_txt != ""], aes(x = 5.35, label = drug_txt),
            hjust = 0, size = 2.15, colour = NEUTRAL[["mut"]], vjust = 0.8) +
  scale_fill_manual(values = TIER_COL, name = "Drug tier (literature-derived)",
                    breaks = c("Tier1", "Tier2", "Tier3"),
                    labels = c("Tier 1: direct target, human data",
                               "Tier 2: target-adjacent / in vitro",
                               "Tier 3: pathway-level only")) +
  scale_x_continuous(limits = c(0, 12.5), breaks = 0:5, expand = expansion(0)) +
  labs(x = "Number of candidate drugs", y = NULL,
       title = "Repurposing candidates by evidence tier",
       subtitle = paste0("Primary tally: P0_drug_tier_by_gene.csv = per-gene top-5 ",
                         "DrugBank hits with Tier labels.\n",
                         "Its superset (3.6all_drug_gene_interactions.csv, ",
                         "NFKB1 22 hits) is reported in the supplementary provenance ",
                         "table only;\nDrugReflector (BRD-xxx) is a separate method ",
                         "and is not merged here. Tier reflects drug-development ",
                         "stage only,\nnot direction or coloc status, so a Tier-1 ",
                         "drug does not imply an unlocked target.")) +
  theme_aging(grid = "x", base_size = BASE) +
  theme(axis.text.y = element_text(face = "bold", size = 8.2),
        legend.key.size = unit(11, "pt"),
        legend.text = element_text(size = 6.4),
        legend.title = element_text(size = 7.0),
        plot.title = element_text(size = 12.2, face = "bold"),
        plot.subtitle = element_text(size = 6.8, lineheight = 1.18),
        plot.margin = margin(4, 8, 4, 4))

# ------------------------------------------------------------
# ------------------------------------------------------------

# ------------------------------------------------------------
# ------------------------------------------------------------
ICD_MAP <- c(
  AB1 = "Infectious & parasitic", C3 = "Neoplasms",
  D3  = "Blood & immune",         E4 = "Endocrine & metabolic",
  F5  = "Mental & behavioural",   G6 = "Nervous system",
  H7  = "Eye & adnexa",           H8 = "Ear & mastoid",
  I9  = "Circulatory",            J10 = "Respiratory",
  K11 = "Digestive",              L12 = "Skin",
  M13 = "Musculoskeletal",        N14 = "Genitourinary",
  O15 = "Pregnancy & childbirth", P16 = "Perinatal",
  Q17 = "Congenital",             R18 = "Symptoms & signs",
  S19 = "Injury & external",      V19 = "Injury & external",
  Z21 = "Health-status factors",  CD2 = "Code-set disease groups",
  KRA = "Drug-reimbursement definition"
)
sec_of <- function(pc) {
  p <- toupper(pc)
  key <- sub("_.*$", "", p)
  out <- unname(ICD_MAP[key])
  out[is.na(out)] <- "Named / other phenotype"
  out
}
ph[, section := sec_of(phenocode)]
ph[, is_ab1 := grepl("^AB1_", toupper(phenocode))]

sec <- ph[BFR_num < 0.05,
          .(n_bfr = .N,
            n_gene = uniqueN(exposure),
            genes = paste(sort(unique(exposure)), collapse = ", ")),
          by = section]
tot <- ph[, .(n_tot = .N), by = section]
sec <- merge(sec, tot, by = "section", all.x = TRUE)
sec[, frac := n_bfr / n_tot]
sec[, is_inf := section == "Infectious & parasitic"]
sec <- sec[order(-n_bfr)]

SEC_COL <- c(`TRUE` = C_BAD, `FALSE` = C_SAFE)

p6 <- ggplot(sec, aes(n_bfr, factor(section, levels = rev(section)))) +
  geom_col(aes(fill = is_inf), width = 0.62, colour = "white", linewidth = 0.35) +
  geom_text(aes(label = paste0(n_bfr, "  (", n_gene, " genes)")),
            hjust = -0.12, size = 2.3, colour = C_TEXT) +
  scale_fill_manual(values = SEC_COL, guide = "none") +
  scale_x_continuous(limits = c(0, max(sec$n_bfr) * 1.55), expand = expansion(0)) +
  labs(x = "Number of Bonferroni-significant PheWAS outcomes (BFR < 0.05)",
       y = NULL,
       title = "Which disease domains carry the off-target signal?",
       subtitle = paste0("FinnGen R11, cis-MR across all outcomes, summed over the ",
                         "eight-gene panel.\nDomains are ICD-10 chapters plus two ",
                         "non-chapter FinnGen coding systems (code-set groups, ",
                         "drug-reimbursement).\nIn red: infectious outcomes (case ",
                         "counts often < 500), excluded from the primary safety ",
                         "readout and kept in the supplementary table only.")) +
  theme_aging(grid = "x", base_size = BASE) +
  theme(axis.text.y = element_text(size = 7.4),
        plot.title = element_text(size = 12.0, face = "bold"),
        plot.subtitle = element_text(size = 6.8, lineheight = 1.18))

# ------------------------------------------------------------
# ------------------------------------------------------------
PANELS <- list(
  P1_phewas_safety_grade    = list(p = p1, w = 8.2, h = 4.6),
  P2_direction_drug_gate    = list(p = p2 <- g2, w = 8.0, h = 5.4),
  P3_phewas_forest_aging    = list(p = p3, w = 9.4, h = 6.2),
  P4_drug_tier              = list(p = p4, w = 9.0, h = 4.2),
  P6_phewas_domain          = list(p = p6, w = 8.4, h = 5.6)
)
STEM <- "Fig5L5"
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
out <- merge(cnt, flg[, .(gene, direction_flag, coloc_status,
                          allow_high_tier_drug, gate1, gate2, top_snp_PP_H4)],
             by.x = "Gene", by.y = "gene", all.x = TRUE)
setorder(out, -n_bfr)
fwrite(out, file.path(DIR, "L5_drug_safety_summary.csv"))
cat("[L5] -> L5_drug_safety_summary.csv\n")
print(out)

fwrite(sec, file.path(DIR, "L5_phewas_domain_summary.csv"))
cat("[L5] -> L5_phewas_domain_summary.csv\n")

cat("status message"); print(cnt[order(-n_bfr), .(Gene, n_tested, n_nom, n_fdr, n_bfr,
                                                       n_strict, safety_grade)])
