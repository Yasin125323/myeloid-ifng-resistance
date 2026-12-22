# Cell-type-resolved interferon signaling reveals a myeloid interferon program in immunotherapy-resistant melanoma that bulk signatures miss

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25531783.svg)](https://doi.org/10.5281/zenodo.25531783)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

**Author:** Muhammad Yasin, MSc — BioVerse (registered with the Federal Board of Revenue [FBR], Pakistan), Post Office Qutabpur, Chak No. 315/WB, Tehsil Dunyapur, District Lodhran, Pakistan
**Corresponding author:** Muhammad Yasin — dogar552@gmail.com — WhatsApp +971509182325

Code, figures, and derived result tables supporting the manuscript of the same title (prepared for *Journal for ImmunoTherapy of Cancer*; not yet published — update this line with the article/preprint link and citation when available).

## Summary

Bulk interferon-gamma (IFN-γ) signatures mix signals from multiple cell types. We reanalyzed melanoma single-cell RNA sequencing (GSE120575) at myeloid-cell resolution and tested whether the resulting program is detectable in bulk transcriptomes (GSE91061).

- **Discovery (GSE120575, Sade-Feldman et al.):** 16,291 CD45+ cells from 48 melanoma samples (anti-PD-1 / anti-CTLA-4). Myeloid-enriched cells were gated with 18-gene myeloid vs 12-gene lymphoid marker scores (see below), yielding **1,728 gated cells**, of which 1,651 cells in 33 patient/timepoint samples with ≥10 myeloid cells entered pseudobulk analysis (9 responder, 24 non-responder; 12 pre-treatment, 21 post-treatment).
- **Pathway result:** myeloid `HALLMARK_INTERFERON_GAMMA_RESPONSE` was enriched in non-responders (NES = 2.835, nominal p = 2.44×10⁻²⁴, BH-adjusted p = 1.22×10⁻²²; 196 measured genes, 82.1% positive log fold change, median logFC 0.458; fgsea leading edge 104 genes). Interferon-alpha response was also enriched (NES = 2.948, adjusted p = 4.25×10⁻¹⁹). No individual gene passed FDR < 0.05 (26,362 genes; minimum adjusted p = 0.132) — a coordinated program, not a single-gene effect. Sensitivity tests: limma `camera` significant for IFN-γ (p = 2.257×10⁻⁷, FDR = 3.762×10⁻⁶); `fry` not significant (directional p = 0.0937, FDR = 0.202).
- **Bulk validation (GSE91061, Riaz et al.):** pre-treatment bulk IFN-γ score (mean log2(FPKM+1) of 198/200 Hallmark IFN-γ genes present (IFI30, IRF9 absent; earlier 108 statement corrected); 10 responders, 39 non-responders) did not separate response groups (median 3.792 vs 3.671; Wilcoxon p = 0.398; AUC = 0.590). Bulk IFN-γ correlated more strongly with a T-cell score (r = 0.872, p = 3.68×10⁻¹⁶) than a myeloid score (r = 0.771, p = 9.11×10⁻¹¹); in a joint model, T-cell β = 0.335 (p = 4.24×10⁻⁸), myeloid β = 0.131 (p = 0.0128), R² = 0.790.

**Interpretation:** a coordinated interferon program is enriched in myeloid cells from immunotherapy-resistant melanoma, but bulk IFN-γ scoring does not recover it because bulk signal is dominated by T-cell-associated inflammation. Chronicity and causality are not proven by these data.

## Myeloid gating definition

A cell was classified as myeloid-enriched when (mean of 18 myeloid markers − mean of 12 lymphoid markers) > 0 **and** at least one of 14 core myeloid markers exceeded 0.5 on the processed log2(TPM+1) scale. This rule reproduces the archived gate exactly (1,728 cells).

- **18 myeloid markers:** TYROBP, MSR1, LYZ, CD86, CD68, S100A8, FCER1G, C1QC, S100A9, ITGAM, CD14, C1QB, C1QA, CD163, CSF1R, FCGR3A, HLA-DRA, AIF1
- **12 lymphoid markers:** CD4, CD79A, NKG7, GNLY, KLRD1, CD8A, MS4A1, CD3D, MZB1, CD19, CD3E, TRAC
- **14 core myeloid markers (>0.5 criterion):** TYROBP, MSR1, LYZ, CD68, S100A8, FCER1G, C1QC, CD14, C1QB, C1QA, CD163, CSF1R, FCGR3A, AIF1

Full lists are in `Table_S8_marker_gene_sets.csv`; per-sample gated counts are in `Table_S6_myeloid_counts.csv`.

## Methods in brief

- Pseudobulk: per patient/timepoint arithmetic mean of log2(TPM+1) across gated myeloid cells; samples with <10 myeloid cells excluded (33 retained). Aggregation implementation: `make_pseudobulk.awk`.
- Differential expression: limma with design ~ response + timepoint, `duplicateCorrelation(block = patient)`, `lmFit` / `contrasts.fit` / `eBayes`; contrast non-responder − responder; Benjamini–Hochberg adjustment.
- Pathway enrichment: fgsea on MSigDB Hallmark sets (`h.all.symbols.gmt`, already in this repository), genes ranked by limma moderated t, minSize = 15, maxSize = 500, seed 42, BH adjustment; camera/fry sensitivity analyses; leading-edge extraction (`Table_S7_leading_edge_genes.csv`).
- Bulk scores: mean log2(FPKM+1) over 198 present Hallmark IFN-γ genes and recovered 10-gene myeloid / 9-present-gene T-cell marker sets (Table S10); Wilcoxon rank-sum tests, AUC, Pearson correlations, multivariable linear model.
- Software: R 4.6.2 (Posit Cloud), limma 3.66, fgsea 1.36.2. See `sessionInfo.txt` and `sessionInfo_versions_note.txt` — note the archived `sessionInfo.txt` captured only base packages; package versions were recorded from the Posit session on 2026-12-22, and a full `sessionInfo()` with limma/fgsea attached should be re-captured at the next end-to-end rerun.

## Contents

| File | Description |
|---|---|
| `analysis_pipeline_completed.R` | Completed pipeline: exact 18/12/14 marker lists and gating helper, limma + fgsea (Tables S1–S2), GSE91061 validation from Table S3 scores |
| `analysis_script.R` | Original Posit Cloud analysis script (skeleton; retained for provenance) |
| `make_pseudobulk.awk` | Pseudobulk aggregation implementation |
| `make_figure1.py` | Generates Figure 1 from verified results |
| `Fig1_workflow_and_key_finding.pdf` / `.png` | Figure 1 — study workflow and key finding |
| `Fig2_IFN_gamma_GSEA.pdf` | Figure 2 — IFN-γ gene-set enrichment |
| `Fig3_GSE91061_pre_boxplot.pdf` | Figure 3 — pre-treatment bulk IFN-γ by response |
| `Fig4_GSE91061_dilution_correlations.pdf` | Figure 4 — bulk IFN-γ vs T-cell/myeloid scores |
| `Table_S1_limma_myeloid_pseudobulk.csv` | Limma differential expression, myeloid pseudobulk (26,362 genes) |
| `Table_S2_fgsea_hallmark.csv` | fgsea Hallmark pathway results |
| `Table_S3_GSE91061_annotation_scores.csv` | GSE91061 sample annotation and IFN-γ / T-cell / myeloid scores |
| `Table_S4_GSE91061_pre_validation.csv` | GSE91061 pre-treatment validation subset |
| `Table_S5_lm_bulk_summary.txt` | Multivariable linear-model summary (bulk IFN-γ ~ T-cell + myeloid scores) |
| `Table_S6_myeloid_counts.csv` | Gated myeloid cells per pseudobulk sample (33 samples, 1,651 cells) |
| `Table_S7_leading_edge_genes.csv` | fgsea leading-edge genes (104 IFN-γ, 64 IFN-α) |
| `Table_S8_marker_gene_sets.csv` | Exact 18 myeloid / 12 lymphoid marker gene sets |
| `sessionInfo.txt`, `sessionInfo_versions_note.txt` | R session record and package-version note (see caveat above) |
| `CITATION.cff`, `.zenodo.json` | Citation and Zenodo archive metadata |
| `LICENSE` | MIT License |

## Reproducing the analysis

1. Download the public source data from GEO: [GSE120575](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120575) (processed single-cell TPM matrix and cell metadata) and [GSE91061](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE91061) (bulk FPKM matrix and clinical annotation). Raw/processed GEO matrices are not redistributed here.
2. In R (4.6.2) with `limma` 3.66 and `fgsea` 1.36.2, score cells with the 18/12 marker sets and apply the gating rule above (`gate_myeloid()` in `analysis_pipeline_completed.R`), then aggregate gated cells to patient/timepoint pseudobulk (≥10 cells/sample; `make_pseudobulk.awk`).
3. Run the limma/fgsea section of `analysis_pipeline_completed.R` (inputs: `pseudobulk_clean.rds`, `myeloid_gate.rds`, `h.all.symbols.gmt`) to regenerate Tables S1–S2, and the GSE91061 section (input: `Table_S3_GSE91061_annotation_scores.csv`) for the bulk validation statistics.
4. Regenerate Figure 1 with `python3 make_figure1.py`.

**Reproducibility note:** bulk score definition and marker lists were recovered by Posit reanalysis (archived score = 198-gene mean, r=1.000; Table S10). P4 annotation sensitivity and camera/fry results are in Table S10. Intermediate `.rds` objects are not in this repository. MSigDB GMT subject to MSigDB terms.

## Data availability

Source data are publicly available from GEO under GSE120575 and GSE91061. All derived data supporting the conclusions are in Tables S1–S8 in this repository. No new human participants were recruited; this is a secondary analysis of publicly available, de-identified data.

## Funding and competing interests

No funding was received for this work from any source. Muhammad Yasin is the owner of BioVerse, a business registered with the Federal Board of Revenue (FBR), Pakistan. No other competing interests are declared.

## Citation

If you use this code or these results, please cite the archived release (concept DOI for the latest version):

> Yasin, M. (2026). *Cell-type-resolved interferon signaling reveals a myeloid interferon program in immunotherapy-resistant melanoma that bulk signatures miss* [Code and derived data]. BioVerse. Zenodo. https://doi.org/10.5281/zenodo.25531783

```bibtex
@software{yasin_myeloid_ifng_2026,
  author    = {Yasin, Muhammad},
  title     = {Cell-type-resolved interferon signaling reveals a myeloid
               interferon program in immunotherapy-resistant melanoma
               that bulk signatures miss},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25531783},
  url       = {https://github.com/Yasin125323/myeloid-ifng-resistance}
}
```

Please also cite the associated manuscript once published (link to be added). Earlier archived version: DOI [10.5281/zenodo.25531784](https://doi.org/10.5281/zenodo.25531784) (v1.0.1); a new release should be cut after this update so the Zenodo record carries the final title, author, and BioVerse affiliation.

## License

MIT License — see [LICENSE](LICENSE). Copyright (c) 2026 Muhammad Yasin, BioVerse. Note: earlier Zenodo records for this repository were archived under CC-BY-4.0; the MIT license applies from this update onward as approved by the author on 2026-12-22.

Sensitivity analyses: Table_S10_sensitivity_summary.csv, Table_S10_bulk_marker_scores.csv, Table_S10_camera_tables.csv, Table_S10_fry_tables.csv, sensitivity_analyses.R.
