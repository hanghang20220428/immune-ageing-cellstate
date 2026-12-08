# Cell-state genetics of ageing biomarkers in immune lineages

Analysis code for the manuscript:

> **Single-cell genetics of ageing biomarkers in immune lineages: telomere length,
> epigenetic clocks and drug targets**

This is a curated release of the twelve scripts that produce every reported number and
figure. Development notes, quality-control scripts and one-off checks are not included.

## What the study asks

Whether the genetic signal linking ageing biomarkers to immune function is resolved at
the level of **cell lineage** or of **cell state**. Using the TenK10K single-cell eQTL
atlas (28 immune cell types), the analysis runs five layers:

1. cell-type-specific cis-Mendelian randomization against telomere length, an
   epigenetic-clock arm and a frailty arm;
2. colocalization over every gene x source x cis-window combination, with a
   prior-sensitivity ladder and a positive control;
3. annotation of retained genes against Roadmap chromatin states;
4. single-cell projection of genetic risk with scDRS, plus a Kitagawa decomposition of
   the age contrast and a trait-side negative control;
5. drug annotation with a prespecified two-gate unlock criterion, and a phenome-wide
   safety screen across 2,202 FinnGen R11 outcomes.

The main result is a negative at the lineage level and a positive at the state level.
Enrichment is undetectable in all eight broad lineages but present in effector and
memory T-cell states. The drug-target set is reported as an upper bound whose
membership depends on which colocalization criterion is applied.

## Files

Scripts are numbered in execution order. Run them top to bottom.

| File | Layer | Purpose |
|---|---|---|
| `00_theme.R` | shared | palette, theme, print-size helpers (sourced by every R script) |
| `01_L1_cisMR.R` | 1 | cis-MR per cell type x gene; causal matrix and FDR table |
| `02_L1_panels.R` | 1 | Figure 2 panels |
| `03_L2_coloc.R` | 2 | coloc across source x window x prior (the cis rerun) |
| `04_L2_panels.R` | 2 | Figure 3 and Figure S2 panels |
| `05_L3_chromatin_overlap.py` | 3 | Roadmap chromatin-state overlap |
| `06_L3_panels.R` | 3 | Figure S10 panels |
| `07_L4_subcluster.R` | 4 | T-cell subclustering for the projection |
| `08_L4_panels.R` | 4 | Figure 4 panels |
| `09_L5_phewas_merge.py` | 5 | PheWAS merge into the safety panel |
| `10_L5_panels.R` | 5 | Figure 5 and Figure 6 panels |
| `11_workflow_figure.R` | — | Figure 1, the analytic workflow |

## Running the code

```bash
git clone <this-repo>.git && cd immune-ageing-cellstate

# R packages
Rscript -e 'install.packages(c("data.table","ggplot2","patchwork","grid"))'
# TwoSampleMR, MendelianRandomization, MRPRESSO, coloc and susieR come from
# their own repositories or CRAN; see the manuscript's Experimental Procedures.

# Python
pip install -r requirements.txt
```

Each R script begins with:

```r
PROJ_ROOT <- Sys.getenv("PROJ_ROOT", ".")
setwd(PROJ_ROOT)
```

Set the environment variable `PROJ_ROOT` to the directory that holds `5.0results/`,
or run the scripts from that directory. Outputs are written to `5.0results/`, which you
must create first.

No input data are redistributed here. See the manuscript's Data availability statement
for accessions.

## Conventions

- Script names carry an `N.M_` prefix following the order of the analysis.
- `00_theme.R` must stay in the same directory as the figure scripts: they call
  `source("00_theme.R")` by relative path.
- Figures are rendered with `cairo_pdf` at the millimetre box each panel occupies in the
  final figure, so text stays editable in Illustrator.

## Archived release

Zenodo DOI (concept, always latest): https://doi.org/10.5281/zenodo.24941241
Zenodo DOI (v1.0.0): https://doi.org/10.5281/zenodo.24941242

## Licence

MIT. See `LICENSE`.

## Citation

See `CITATION.cff`.
