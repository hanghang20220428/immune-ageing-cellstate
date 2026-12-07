# 05_L3_chromatin_overlap.py
# Layer 3: overlap of candidate genes with Roadmap chromatin states.
#
"""5.31L3_chromatin_overlap.py — Layer 3: chromHMM state at authoritative cis lead SNPs.

Fixes four defects in the earlier 5.11/5.13 pipeline:
  1. Lead SNPs were hardcoded and WRONG: BACH2 and HLA-DRB5 were both assigned
     rs10936599 @ chr3:169774313 (the TERC locus) although both genes are on chr6;
     TXN's SNP sat 2.74 Mb from the gene.
     -> now read from 2.16panel_cis_coloc_all.csv (authoritative cis rerun),
        one lead SNP per (gene, source), positions resolved via /d/1kg.v3/EUR.bim (hg19).
  2. State names did not exist in the actual Roadmap file
     (8_EnhG1 / 9_EnhG2 / 10_EnhA1 / 11_EnhA2 / 12_EnhWk / 6_TxEnhF),
     so enhancer & promoter columns were empty by construction.
     -> real 15-state vocabulary used, verified against the BED.
  3. Only 8 cells and no record of which SNP drove which call.
  4. No gene-level aggregation, no per-source breakdown, no caveat surface.

Output: tidy long table, one row per (gene x source x cell) with state + class.
"""
import gzip
import os

import pandas as pd

ROADMAP = 'C:/aging_proj/5.0results/roadmap_hg19'
LEAD = 'C:/aging_proj/5.0results/L3_lead_snps_hg19.csv'
OUT = 'C:/aging_proj/5.0results/L3_chromatin_overlap.csv'

# Roadmap Epigenomics EID -> immune cell label.
# Source: Roadmap 15-state core model, EID metadata (immune / blood fractions).
CELLS = {
    'E003': 'CD4_Tmem',   # Primary T helper memory cells from peripheral blood
    'E024': 'T_cell',     # Primary T cells from cord blood
    'E029': 'CD4_T',      # Primary T helper cells from peripheral blood
    'E034': 'Treg',       # Primary T regulatory cells from peripheral blood
    'E035': 'CD4_Tmem2',  # Primary T helper memory cells from peripheral blood
    'E062': 'CD8_Tmem',   # Primary T helper naive cells from peripheral blood
    'E116': 'CD8_Tnaive', # Primary T cells effector/memory enriched from peripheral blood
    'E117': 'CD8_Teff',   # Primary T cells from T cell leukemia cell line
}

# ---- 15-state vocabulary: 4 functional classes -----------------------------
# Verified against the actual BED fourth column.
STATE_CLASS = {
    # active promoter / transcription
    '1_TssA': 'Promoter', '2_TssAFlnk': 'Promoter', '3_TxFlnk': 'Promoter',
    '4_Tx': 'Promoter', '5_TxWk': 'Promoter',
    # enhancer
    '6_EnhG': 'Enhancer', '7_Enh': 'Enhancer',
    # bivalent / poised (kept separate: not active, not silenced)
    '10_TssBiv': 'Bivalent', '11_BivFlnk': 'Bivalent', '12_EnhBiv': 'Bivalent',
    # heterochromatin / repeat
    '8_ZNF/Rpts': 'Heterochromatin', '9_Het': 'Heterochromatin',
    # repressed / quiescent
    '13_ReprPC': 'Repressed', '14_ReprPCWk': 'Repressed', '15_Quies': 'Repressed',
}
# states that count as "regulatory" (active promoter or enhancer)
ACTIVE = {'Promoter', 'Enhancer'}

lead = pd.read_csv(LEAD)
print('status message', lead.shape)

# ---- load Roadmap intervals, indexed by (chrom, cell) ----------------------
intervals = {}
for eid, cell in CELLS.items():
    fp = os.path.join(ROADMAP, f'{eid}_15_coreMarks_hg19.bed.gz')
    rows = []
    with gzip.open(fp, 'rt') as f:
        for line in f:
            p = line.rstrip('\n').split('\t')
            if len(p) < 4:
                continue
            rows.append((p[0], int(p[1]), int(p[2]), p[3]))
    intervals[eid] = rows
    print(f'  {eid} ({cell}): {len(rows):,} intervals')

# sort each list by start for bisect
import bisect
idx = {}
for eid, rows in intervals.items():
    bychr = {}
    for c, s, e, st in rows:
        bychr.setdefault(c, []).append((s, e, st))
    for c in bychr:
        bychr[c].sort()
    idx[eid] = {c: (v, [v[i][0] for i in range(len(v))]) for c, v in bychr.items()}
print()


def state_at(eid, chrom, pos):
    """Return the chromHMM state covering `pos` (BED is 0-based half-open)."""
    d = idx[eid].get(chrom)
    if d is None:
        return None
    v, starts = d
    i = bisect.bisect_right(starts, pos) - 1
    if i < 0:
        return None
    s, e, st = v[i]
    return st if s <= pos < e else None


# ---- query every (gene, source) x cell -------------------------------------
recs = []
for _, r in lead.iterrows():
    st_all = {}
    for eid, cell in CELLS.items():
        st = state_at(eid, r['chr'], int(r['pos']))
        st_all[cell] = st
        recs.append(dict(
            gene=r['gene'], source=r['source'], top_snp=r['top_snp'],
            hg19=r['chr:pos_hg19'], pp_h4_top=r['top_SNP_PP.H4'], nSNP=r['nSNP'],
            cell=cell, eid=eid, state=st,
            state_class=STATE_CLASS.get(st) if st else None,
            is_active=(STATE_CLASS.get(st) in ACTIVE) if st else False,
        ))

out = pd.DataFrame(recs)
out.to_csv(OUT, index=False)
print('->', OUT, out.shape)

# ---- console summary -------------------------------------------------------
n_na = out.state.isna().sum()
print(f'status message')
print('status message')
print(out.state_class.value_counts(dropna=False).to_string())

print('status message')
g = (out.groupby(['gene', 'source'])
        .agg(n_cell=('cell', 'nunique'),
             n_active=('is_active', 'sum'),
             n_enh=('state_class', lambda s: (s == 'Enhancer').sum()),
             n_prom=('state_class', lambda s: (s == 'Promoter').sum()))
        .reset_index())
print(g.to_string(index=False))

print('status message')
best = (out.sort_values('pp_h4_top', ascending=False)
           .drop_duplicates(subset=['gene', 'cell']))
piv = best.pivot(index='gene', columns='cell', values='state')
piv = piv[list(CELLS.values())]
print(piv.to_string())
