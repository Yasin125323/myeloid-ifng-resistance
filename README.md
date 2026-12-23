# A suggestive, fragile myeloid interferon-response signal in melanoma checkpoint-blockade non-responders: a cautious reanalysis of GSE120575 with bulk-cohort comparison

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25531783.svg)](https://doi.org/10.5281/zenodo.25531783)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

**Author:** Muhammad Yasin, MSc — BioVerse (registered with the Federal Board of Revenue [FBR], Pakistan), Post Office Qutabpur, Chak No. 315/WB, Tehsil Dunyapur, District Lodhran, Pakistan
**Corresponding author:** Muhammad Yasin (ORCID: https://orcid.org/0009-0006-7884-1338) — dogar552@gmail.com — WhatsApp +971509182325

**Version 1.3.0 (23 December 2026) — cautious revision.** Code, manuscript, supplementary material, and derived result tables (Tables S1–S13 in the full repository; this update adds/replaces the files listed below). The manuscript is **not yet published**; journal submission is paused pending author review. Independent myeloid-resolved validation and real deconvolution are still required before any biomarker claim.

## Summary

Bulk interferon-gamma (IFN-γ) signatures mix signals from multiple cell types. We reanalyzed melanoma single-cell RNA sequencing (GSE120575) at myeloid-cell resolution and compared with bulk transcriptomes (GSE91061), with a deliberately cautious interpretation after external critique.

- **Discovery (GSE120575):** 16,291 CD45+ cells, 48 samples; 1,728 gated myeloid cells, 1,651 in 33 pseudobulk samples (9 responder, 24 non-responder; 12 pre, 21 post).
- **Signal is broad and fragile, not IFN-γ-specific:** corrected explicit-level rerun (Table S13) reproduces IFN-γ NES 2.835, median logFC +0.458 (non-responder − responder), but IFN-α NES 2.948 is higher, 48/50 Hallmark sets have NES>0, 37 are fgsea-significant, and no gene passes FDR<0.05 (0/26,362, min adj.P=0.132). fgsea adjusted p-values treat genes as independent and are overstated.
- **Correlation-aware tests disagree:** pre-treatment-only (n=12) camera FDR=3.76×10⁻⁶, fry FDR=0.202 (not significant). Relabelling patient P4, annotated in both response groups, abolishes camera significance.
- **Cell-count attenuation:** adjusting for log gated-cell count reduces all-33 IFN-γ median logFC 0.458→0.297 (−35%) and pre-only 0.624→0.531 (−15%).
- **Bulk comparison (GSE91061):** pre-treatment bulk IFN-γ (198/200 genes present; 10 vs 39) did not separate response (AUC 0.590, p=0.398, 95% CI 0.36–0.80) — an imprecise null, not proof of masking. It tracked T-cell score (r=0.872) more than myeloid (r=0.771); standardized β T-cell 0.67 vs myeloid 0.27. Expanded marker scores in Table S13 are simple mean marker scores, **not MCP-counter/CIBERSORTx deconvolution**.

**Interpretation:** a suggestive, fragile myeloid interferon-response signal in non-responders. Chronicity, causality, IFN-γ specificity, and clinical biomarker utility are **not** proven.

## What changed in v1.3.0

- Cautious title/framing replacing earlier stronger claims; `manuscript.md` and `supplementary.md` updated (Markdown authoritative; DOCX/PDF not in this update).
- Table S11: critique checks. Table S12: direction-proof rerun (explicit factor levels; all-33 values superseded by S13 due to patient-regex flaw). Table S13: corrected-patient rerun (Post_P3_2→P3, Post_P28_2→P28; 26 patients), log-cell sensitivity, bulk marker scores/standardized betas.
- `rerun_direction_proof.R` / output and `corrected_rerun.R` / output archived with full sessionInfo (R 4.6.2, limma 4.0.1, fgsea 1.40.0 in reruns).
- CITATION.cff and .zenodo.json updated to cautious title and Tables S1–S13.

## Contents of this update

| File | Description |
|---|---|
| `manuscript.md` | Cautious revised manuscript |
| `supplementary.md` | Supplementary material incl. S11–S13 notes |
| `Table_S11_critique_checks.csv` | Critique verification checks |
| `Table_S12_*` | Direction-proof rerun summary/designs/fgsea/camera/fry |
| `Table_S13_*` | Corrected rerun summary/designs/DEG/fgsea/camera/fry/marker scores/betas |
| `rerun_direction_proof.R`, `rerun_direction_proof_output.txt` | Direction-proof script and output |
| `corrected_rerun.R`, `corrected_rerun_output.txt` | Corrected-patient rerun script and output |
| `CITATION.cff`, `.zenodo.json` | Citation / Zenodo metadata (Tables S1–S13) |
| `README.md` | This file |

Earlier files (Tables S1–S10, figures, pipeline code, LICENSE) remain in the repository from v1.2.1.

## Data availability / funding / competing interests

Source data: GEO GSE120575 and GSE91061 (public, de-identified; no new participants). Derived tables S1–S13 in this repository. No funding was received. Muhammad Yasin is owner of BioVerse (FBR-registered, Pakistan); no other competing interests.

## Citation

> Yasin, M. (2026). *A suggestive, fragile myeloid interferon-response signal in melanoma checkpoint-blockade non-responders: a cautious reanalysis of GSE120575 with bulk-cohort comparison* [Code and derived data]. BioVerse. Zenodo. https://doi.org/10.5281/zenodo.25531783

Concept DOI above resolves to latest version; v1.2.1 version DOI was 10.5281/zenodo.25540131. A v1.3.0 release will mint a new version DOI on archiving.

## License

MIT — see LICENSE in repository. Copyright (c) 2026 Muhammad Yasin, BioVerse.
