# Myeloid IFN-gamma signaling and immunotherapy resistance

## Discovery cohort
- Dataset: GSE120575 (Sade-Feldman et al., melanoma, anti-PD-1/anti-CTLA4)
- Cells: 16,291 CD45+ cells from 48 tumor samples
- Myeloid gating: 18 myeloid vs 12 lymphoid marker score difference > 0 and >=1 core myeloid marker > 0.5
- Pseudobulk: log2(TPM+1) arithmetic mean per patient/timepoint, >=10 myeloid cells
- Differential expression: limma lmFit + eBayes with duplicateCorrelation(block = patient)
- Pathway enrichment: fgsea, MSigDB Hallmark, minSize=15, maxSize=500, BH FDR

## Validation cohort
- Dataset: GSE91061 (Riaz et al., melanoma, anti-PD-1)
- Pre-treatment: 49 valid samples (39 Non-responder, 10 Responder)
- On-treatment: 56 samples; Paired Pre-On: 42 patients
- IFN-gamma score: mean log2(FPKM+1) of 108/200 Hallmark IFN-gamma genes
- Statistics: Wilcoxon rank-sum test; manual AUC with bootstrap 95% CI

## Key results
- Discovery GSE120575 myeloid pseudobulk: HALLMARK_INTERFERON_GAMMA_RESPONSE NES = 2.835, padj = 1.22e-22 (enriched in Non-responders)
- Bulk GSE91061 Pre: Wilcoxon W = 160, p = 0.3979, AUC = 0.59 (95% CI 0.354-0.825)
- Bulk IFN-gamma correlates with T-cell score r = 0.872 (p = 3.68e-16) and myeloid score r = 0.771 (p = 9.11e-11)
- Multivariable lm: T-cell beta = 0.334 (p = 6.55e-8), myeloid beta = 0.132 (p = 0.0128), R2 = 0.790

## Files
- Table_S1_limma_myeloid_pseudobulk.csv
- Table_S2_fgsea_hallmark.csv
- Table_S3_GSE91061_annotation_scores.csv
- Table_S4_GSE91061_pre_validation.csv
- Table_S5_lm_bulk_summary.txt
- Fig2_IFN_gamma_GSEA.pdf
- Fig3_GSE91061_pre_boxplot.pdf
- Fig4_GSE91061_dilution_correlations.pdf
- sessionInfo.txt

## Data availability
- GSE120575: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120575
- GSE91061: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE91061

