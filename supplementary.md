# Supplementary material

Author: Muhammad Yasin, MSc (Zoology, Virtual University of Pakistan), BioVerse (registered with the Federal Board of Revenue [FBR], Pakistan), Post Office Qutabpur, Chak No. 315/WB, Tehsil Dunyapur, District Lodhran, Pakistan

Corresponding author: Muhammad Yasin. Email: dogar552@gmail.com. WhatsApp: +971509182325.

Funding: No funding was received for this work from any source. Competing interests: Muhammad Yasin is the owner of BioVerse; no other competing interests are declared.

## Supplementary methods note
Discovery pseudobulk used mean log2(TPM+1) across marker-gated myeloid cells per patient/timepoint, minimum 10 cells, limma duplicateCorrelation(block=patient), response + timepoint design, fgsea Hallmark minSize=15 maxSize=500 seed 42. Bulk IFN-gamma score used mean log2(FPKM+1) across 198 of 200 Hallmark IFN-gamma genes present in GSE91061 (absent IFI30, IRF9). Earlier '108' statements were a documentation error: Posit reanalysis (22 Dec 2026) showed the archived score correlates r=1.000 with the 198-gene mean (AUC 0.590, Wilcoxon p=0.398, matching the manuscript), while top-108-by-mean/variance scores gave AUC 0.582/0.592 and did not reproduce it. Bulk myeloid score = mean of CD14, CD68, CSF1R, CD163, C1QA, C1QB, C1QC, TYROBP, FCER1G, AIF1 (r=1.000 vs archived). Bulk T-cell score = mean of CD3D, CD3E, CD3G, CD8A, CD8B, CD4, TRAC, TRBC1, GZMK (TRBC2 absent; r=1.000 vs archived). Software: R 4.6.2, limma 3.66, fgsea 1.36.2 (versions from Posit session; archived sessionInfo.txt lists base packages only).

## Marker gene sets used for myeloid gating (Supplementary Table S8)
- Myeloid marker set (18 genes): TYROBP, MSR1, LYZ, CD86, CD68, S100A8, FCER1G, C1QC, S100A9, ITGAM, CD14, C1QB, C1QA, CD163, CSF1R, FCGR3A, HLA-DRA, AIF1.
- Lymphoid marker set (12 genes): CD4, CD79A, NKG7, GNLY, KLRD1, CD8A, MS4A1, CD3D, MZB1, CD19, CD3E, TRAC.
- Source: exact lists recovered from the Posit project report (2026-12-22) and supplied in `supplementary/Table_S8_marker_gene_sets.csv`. A cell was classified as myeloid-enriched when the myeloid-minus-lymphoid score difference was >0 and at least one core myeloid marker exceeded 0.5. Core-marker subset (maximal gate-reproducing reconstruction; 64 subsets reproduce gate, original not uniquely identified) 22 December 2026 from archived marker_mat.rds/scores.rds/myeloid_gate.rds: TYROBP, MSR1, LYZ, CD68, S100A8, FCER1G, C1QC, CD14, C1QB, C1QA, CD163, CSF1R, FCGR3A, AIF1 (14 genes). Score difference >0 plus max core marker >0.5 reproduces the archived gate exactly: 1,728 cells total, 1,651 in 33 samples with at least 10 cells. Bulk marker lists and the 198-gene score definition were recovered/confirmed by Posit reanalysis (see Table S10).

## Supplementary sensitivity results (recomputed 2026-12-22 from Tables S1-S4)
- No gene FDR<0.05; minimum adj.P=0.132; 57 genes nominal p<0.001.
- IFN-gamma Hallmark: 196/200 genes measured; median logFC 0.458; 82.1% positive.
- IFN-alpha Hallmark: 95/97 measured; median logFC 0.556; 91.6% positive.
- Pre-treatment bulk AUC bootstrap (20,000 stratified resamples, seed 42; Table S9): 0.590, percentile 95% CI 0.364-0.800 (DeLong 95% CI 0.359-0.787).
- On-treatment AUC 0.646 p=0.117; paired delta AUC 0.471 p=0.806; PD-only sensitivity AUC 0.630 p=0.248.
- T-cell score AUC 0.651 p=0.147; myeloid score AUC 0.549 p=0.646; T-adjusted residual IFN-gamma AUC 0.395 p=0.315.

## Files
Tables S1-S10 (S8 marker sets; S9 recomputed sensitivities; S10 Posit sensitivity analyses incl. P4/camera/fry and bulk score audit), Figures 2-4 source PDFs, README, sessionInfo, GMT and awk script archived in GitHub release v1.2.1 (Zenodo version DOI 10.5281/zenodo.25540131). Posit archive and marker/gate RDS files were exported and verified (see below).

## Posit export verification (2026-12-22)
- Exported archive `myeloid_ifng_archive.zip` (1,237,254 bytes) plus README/analysis_script.R/sessionInfo.txt/sample_anno.tsv/mye_map.tsv. All 13 archive files are byte-identical (md5) to the supplementary copies in the original GitHub archive.
- sample_anno.tsv: 33 pseudobulk samples (9 responder, 24 non-responder; 12 Pre, 21 Post).
- mye_map.tsv: 1,651 gated myeloid cells across those 33 samples (11-352 cells/sample); the remaining gated cells (1,728 total) fell in samples below the >=10-cell threshold. Per-sample counts are in Table_S6_myeloid_counts.csv.
- Sensitivity analyses reported from Posit objects not present in the export: camera significant, fry not significant for Hallmark IFN-gamma; fgsea leading edge = 104 genes. Exact statistics (from Posit browser inspection): camera IFN-gamma 196 genes Up p=2.257e-07 FDR=3.762e-06; IFN-alpha 95 Up p=9.716e-09 FDR=4.858e-07. fry IFN-gamma directional p=0.0937 FDR=0.202 mixed p~1.0; IFN-alpha p=0.0906 FDR=0.202 mixed p~1.0. Leading edge recomputed from Table S1+GMT = 104 IFN-gamma / 64 IFN-alpha genes, matching Posit; full lists in Table_S7_leading_edge_genes.csv.
- An additional unverified Posit results object was not exported and no result from it is reported in the manuscript.

## Posit sensitivity analyses (Table S10, 22 Dec 2026)
- P4 is labelled in both arms (Pre_P4 non-responder 110 cells; Post_P4 responder 16 cells). Camera IFN-gamma FDR: baseline 33 samples 2.34e-05; exclude P4 0.0016; relabel P4 both responder 0.159 (not significant); relabel both non-responder 3.73e-04; pre-only n=12 3.76e-06; pre-only exclude P4 1.93e-04; pre relabel P4 responder 0.374; cell-count weighted 3.06e-10; exclude Post_P28+Post_P28_2 5.20e-06.
- Fry IFN-gamma FDR was non-significant in all unweighted scenarios (baseline 0.188; pre-only 0.202) and borderline weighted (0.057).
- Direction 'Down' in sensitivity files is responder-vs-non-responder coding, i.e. higher in non-responders, consistent with fgsea.
- Full files: Table_S10_sensitivity_summary.csv, Table_S10_bulk_marker_scores.csv, Table_S10_camera_tables.csv, Table_S10_fry_tables.csv, sensitivity_analyses.R.

## Critique-response update (23 Dec 2026) — JITC PAUSED
External critique verified in CRITIQUE_RESPONSE_AUDIT_2026-12-23.md; checks in supplementary/Table_S11_critique_checks.csv. Key corrections: 12 Pre / 21 Post (not 24 on-treatment); 48/50 Hallmark NES>0, 37 padj<0.05; 0 genes FDR<0.05 (min adj.P=0.132); fry FDR non-significant in all unweighted scenarios (baseline 0.188, pre-only 0.202); P4 relabelling abolishes camera (all-33 p=0.102, pre-only p=0.194); standardized bulk betas T-cell 0.672 vs myeloid 0.265; marker-score AUCs (myeloid-T 0.372) are not MCP-counter/CIBERSORTx deconvolution. Contrast direction is consistent across primary (+0.458 median logFC, labelled NR-R) and sensitivity (-0.450, R-NR, explicit factor levels) but primary positional design renaming was unsafe without factor-level assertion; code now asserts explicit levels and a single-script Posit rerun archiving design/factor levels is required before any submission. sessionInfo.txt still lists base packages only — recapture on rerun. S8 provenance remains Posit-report recovery; core-14 non-unique. No submission/payment/upload without Muhammad's new approval.


## Posit direction-proof rerun (Table S12, 23 Dec 2026) — JITC still PAUSED
- Export verified: 13 files (script, output, summary, DEG all33/pre-only, fgsea/camera/fry all33/pre-only, design all33/pre-only). Summary/design/fgsea/camera/fry/script/output copied as Table_S12_* / rerun_direction_proof.* in supplementary/.
- Explicit levels: response Responder|Non-responder, timepoint Pre|Post; design ~0+response+timepoint (all33), ~0+response (pre-only); contrast non-responder minus responder.
- All33 (9 R/24 NR): IFN-γ median logFC +0.445, mean +0.488, fgsea NES 2.734, padj 2.65e-21, camera Up FDR 1.38e-6, fry directional p=0.040 FDR=0.195, mixed FDR=0.155. 49/50 NES>0, 37 padj<0.05, 0 genes FDR<0.05 (min adj.P=0.163).
- Pre-only (4 R/8 NR): median +0.624, NES 2.344, padj 4.23e-15, camera FDR 3.76e-6, fry directional p=0.094 FDR=0.202, mixed FDR=0.214.
- Implicit alphabetical character coding + original positional renaming would flip sign (-0.445). Archived S1 median +0.458 is close to explicit +0.445 (logFC r=0.999), so S1 was not produced by that exact implicit execution; provenance gap disclosed, direction now proven by rerun.
- Rerun flaw: patient regex `_2S$` instead of `_2$`, so Post_P3_2/Post_P28_2 treated as distinct patients in duplicateCorrelation (consensus 0.158); explains small all33 differences from S1. Pre-only unaffected. Corrected-patient rerun still desirable before submission.
- Rerun sessionInfo: R 4.6.2, limma 4.0.1, fgsea 1.40.0, Ubuntu 24.04.5 (full output archived).

## Corrected-patient rerun (Table S13, 23 Dec 2026) — JITC still PAUSED
- Export verified: 17 files (script, output, summary, DEG/fgsea/camera/fry for all-33 and pre-only base + log-cell models, designs, marker definitions, bulk marker scores all/pre, group means, correlations, standardized betas). Copied as Table_S13_* / corrected_rerun.* in supplementary/. Patient derivation corrected (`_2$`): Post_P3_2→P3, Post_P28_2→P28; 26 patients (was 28 in S12). Explicit levels Responder|Non-responder, Pre|Post; contrast non-responder minus responder. MCPcounter package installed: FALSE — bulk scores are simple mean marker scores, **not MCP-counter/CIBERSORTx deconvolution**.
- All-33 base (9 R/24 NR, consensus correlation 0.227): IFN-γ median logFC +0.458, mean +0.499, 82.1% positive, fgsea NES 2.835, padj 1.22e-22, IFN-α NES 2.948 padj 4.25e-19, camera Up FDR 1.38e-6, fry p=0.036 mixed FDR 0.114. 48/50 NES>0, 37/50 fgsea padj<0.05, 28 camera FDR<0.05, 0 fry mixed FDR<0.05, 0/26,362 genes FDR<0.05 (min adj.P=0.132). Exactly reproduces archived S1/S2 primary values; supersedes S12 all-33 (+0.445/NES 2.734).
- All-33 log-cell-adjusted: median +0.297 (−35% vs base), NES 2.461, padj 3.08e-13, camera FDR 4.82e-4, fry p=0.191 mixed FDR 0.889; fgsea-significant Hallmark sets 37→14, camera-significant 28→4.
- Pre-only base (4 R/8 NR): median +0.624, NES 2.344, padj 4.23e-15, camera FDR 3.76e-6, fry p=0.094 mixed FDR 0.214; 47/50 NES>0, 29 fgsea-significant.
- Pre-only log-cell-adjusted: median +0.531 (−15%), NES 1.729, padj 1.31e-5, camera FDR 0.00186, fry p=0.241 mixed FDR 0.932; fgsea-significant sets 29→18.
- Bulk marker scores (pre, n=49; definitions Table_S13_marker_definitions.csv): correlations with IFN-γ score T-cell r=0.876, NK 0.859, myeloid/monocytic 0.783, B-cell 0.582, endothelial 0.504, fibroblast 0.495. Standardized betas (response + T + myeloid/monocytic): T 0.693 (p=7.16e-8), myeloid/monocytic 0.257 (p=0.018), non-responder 0.059 (p=0.398), R²=0.801. All-marker model: T 0.637 (p=0.0075), myeloid/monocytic 0.109 (p=0.467), NK 0.225, B −0.104, fibroblast −0.069, endothelial 0.156, non-responder 0.061, R²=0.812. Earlier archived-score standardized betas (T 0.672 vs myeloid 0.265) are consistent.
- SessionInfo: R 4.6.2, limma 4.0.1, fgsea 1.40.0, Ubuntu 24.04.5. No submission/payment/upload without Muhammad's new approval.
