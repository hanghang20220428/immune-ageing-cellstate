# 09_L5_phewas_merge.py
# Layer 5: merge per-gene PheWAS results into the eight-gene safety panel.
#
# -*- coding: utf-8 -*-
"""
5.1merge_phewas_8panel.py
"""
import pandas as pd, numpy as np, os

RES_ASCII = r"K:/results_ascii"
RES5 = r"status message"

GENES_ASCII = ["BACH2", "HIVEP3", "HLA-DRB5", "NFKB1", "SYNE2"]
GENES_5 = ["PLOD1", "CAPN15", "TXN"]

N_OUTCOME = 2202
BONF = 0.05 / N_OUTCOME

def norm(df, gene):
    df = df.copy()
    df["exposure"] = gene
    for c in ["id.exposure","id.outcome","outcome","exposure","method","nsnp",
              "b","se","pval","phenocode","lo_ci","up_ci","or","or_lci95",
              "or_uci95","het_Qval","pleio_pval","direction"]:
        if c not in df.columns:
            df[c] = np.nan
    for c in ["nsnp","b","se","pval","lo_ci","up_ci","or","or_lci95","or_uci95"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    if df["or"].isna().all():
        df["lo_ci"] = df["b"] - 1.96*df["se"]
        df["up_ci"] = df["b"] + 1.96*df["se"]
        df["or"] = np.exp(df["b"])
        df["or_lci95"] = np.exp(df["b"] - 1.96*df["se"])
        df["or_uci95"] = np.exp(df["b"] + 1.96*df["se"])
    return df

frames = []
report = []

for g in GENES_ASCII:
    p = f"{RES_ASCII}/PheWAS_{g}_all.csv"
    d = pd.read_csv(p, dtype=str)
    n_all = len(d)
    d = d[d["method"] == "Inverse variance weighted"]
    d = norm(d, g)
    frames.append(d)
    report.append((g, "results_ascii", n_all, len(d)))

for g in GENES_5:
    p = f"{RES5}/PheWAS_{g}_all.csv"
    d = pd.read_csv(p, dtype=str)
    n_all = len(d)
    d = d[d["method"] == "Inverse variance weighted"]
    d = norm(d, g)
    frames.append(d)
    report.append((g, "5.0results", n_all, len(d)))

all_df = pd.concat(frames, ignore_index=True)
all_df["pval"] = pd.to_numeric(all_df["pval"], errors="coerce")

cols = ["exposure","id.exposure","id.outcome","phenocode","outcome","method","nsnp",
        "b","se","pval","lo_ci","up_ci","or","or_lci95","or_uci95",
        "het_Qval","pleio_pval","direction"]
all_df = all_df[cols]

all_df["FDR"] = np.nan
all_df["BFR"] = np.nan
for g, sub in all_df.groupby("exposure"):
    p = sub["pval"].values
    m = np.sum(~np.isnan(p))
    order = np.argsort(np.where(np.isnan(p), np.inf, p))
    ranked = p[order]
    q = np.full(len(p), np.nan)
    prev = 1.0
    for i in range(m-1, -1, -1):
        idx = order[i]
        val = ranked[i] * m / (i+1)
        prev = min(prev, val)
        q[idx] = prev
    all_df.loc[sub.index, "FDR"] = q
    all_df.loc[sub.index, "BFR"] = np.minimum(p * m, 1.0)

all_df = all_df.sort_values(["exposure","pval"])
all_df.to_csv(f"{RES5}/PheWAS_8panel_all.csv", index=False)

rows = []
for g, sub in all_df.groupby("exposure"):
    p = sub["pval"].dropna()
    n_out = len(p)
    n_nom = int((p < 0.05).sum())
    n_fdr = int((sub["FDR"] < 0.05).sum())
    n_bonf = int((p < BONF).sum())
    grade = "clean" if n_bonf <= 5 else ("moderate" if n_bonf <= 15 else "caution")
    rows.append(dict(Gene=g, n_outcomes=n_out, n_nominal=n_nom,
                     n_FDR=n_fdr, n_Bonferroni=n_bonf, safety_grade=grade))
safety = pd.DataFrame(rows).sort_values("n_Bonferroni")
safety.to_csv(f"{RES5}/PheWAS_8panel_safety_profile.csv", index=False)

sig = all_df[all_df["pval"] < BONF].copy()
sig.to_csv(f"{RES5}/PheWAS_8panel_Bonferroni_sig.csv", index=False)

print("status message")
for r in report:
    print(f"{r[0]:<10} {r[1]:<14} all={r[2]:<7} IVW={r[3]}")
print(f"status message")
print(f"status message")
print("status message")
print(safety.to_string(index=False))
print(f"status message")
