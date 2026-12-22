# Completed analysis pipeline — Muhammad Yasin, BioVerse
# Manuscript: Cell-type-resolved interferon signaling reveals a myeloid interferon
# program in immunotherapy-resistant melanoma that bulk signatures miss
# Exact 18/12 marker lists recovered from Posit project (2026-12-22); see Table S8.
# 14-gene core-marker subset verified 2026-12-22 to reproduce the archived gate
# exactly (1,728 gated cells; 1,651 in 33 pseudobulk samples with >=10 cells).
# Still to confirm before fully end-to-end rerun from raw GEO files: bulk
# T-cell/myeloid marker lists and gene-ID rule yielding 108/200 IFN-gamma genes.
# Software: R 4.6.2, limma 3.66, fgsea 1.36.2 (see sessionInfo_versions_note.txt).
# Inputs in working directory: GEO matrices, h.all.symbols.gmt
myeloid18 <- c("TYROBP", "MSR1", "LYZ", "CD86", "CD68", "S100A8", "FCER1G", "C1QC", "S100A9", "ITGAM", "CD14", "C1QB", "C1QA", "CD163", "CSF1R", "FCGR3A", "HLA-DRA", "AIF1")
lymphoid12 <- c("CD4", "CD79A", "NKG7", "GNLY", "KLRD1", "CD8A", "MS4A1", "CD3D", "MZB1", "CD19", "CD3E", "TRAC")
core14 <- c("TYROBP", "MSR1", "LYZ", "CD68", "S100A8", "FCER1G", "C1QC",
            "CD14", "C1QB", "C1QA", "CD163", "CSF1R", "FCGR3A", "AIF1")
stopifnot(length(myeloid18) == 18L, length(lymphoid12) == 12L,
          length(core14) == 14L, all(core14 %in% myeloid18))
# Marker-score gating helper. expr: genes x cells matrix on processed
# log2(TPM+1) scale. Default core set is the verified 14-gene subset.
gate_myeloid <- function(expr, core_myeloid = core14) {
  stopifnot(all(myeloid18 %in% rownames(expr)), all(lymphoid12 %in% rownames(expr)),
            length(core_myeloid) > 0L, all(core_myeloid %in% myeloid18))
  score_diff <- colMeans(expr[myeloid18, , drop = FALSE]) - colMeans(expr[lymphoid12, , drop = FALSE])
  core_max <- apply(expr[core_myeloid, , drop = FALSE], 2, max)
  score_diff > 0 & core_max > 0.5
}
suppressPackageStartupMessages({library(limma); library(fgsea)})
set.seed(42)
# STEP 4-5 verified from original script
pb <- readRDS('pseudobulk_clean.rds'); anno <- readRDS('myeloid_gate.rds')$sample_anno
anno$timepoint <- ifelse(grepl('^Pre_', anno$sample), 'Pre', 'Post')
anno$patient <- sub('_2$', '', sub('^(Pre|Post)_', '', anno$sample))
design <- model.matrix(~ 0 + response + timepoint, data=anno); colnames(design) <- c('Responder','NonResponder','Post')
corfit <- duplicateCorrelation(pb, design, block=anno$patient)
fit <- lmFit(pb, design, block=anno$patient, correlation=corfit$consensus)
cont <- makeContrasts(NonResponder_vs_Responder=NonResponder-Responder, levels=design)
fit2 <- eBayes(contrasts.fit(fit, cont))
deg <- topTable(fit2, coef='NonResponder_vs_Responder', number=Inf, adjust.method='BH')
write.csv(deg,'Table_S1_limma_myeloid_pseudobulk.csv')
gmt <- readLines('h.all.symbols.gmt'); parts <- strsplit(gmt,'\t',fixed=TRUE)
pathways <- setNames(lapply(parts,function(x)x[-c(1,2)]), sapply(parts,`[`,1))
ranks <- sort(setNames(deg$t, rownames(deg)), decreasing=TRUE)
fg <- fgsea(pathways, ranks, minSize=15, maxSize=500)
write.csv(as.data.frame(fg[order(fg$padj),c('pathway','NES','pval','padj','size')]),'Table_S2_fgsea_hallmark.csv',row.names=FALSE)
# STEP 6 validation from Table S3 scores (bulk score construction still requires bulk marker lists + ID map)
s3 <- read.csv('Table_S3_GSE91061_annotation_scores.csv')
pre <- subset(s3, visit=='Pre' & !is.na(ifng_score) & !is.na(response_binary))
print(wilcox.test(ifng_score~response_binary, data=pre))
print(cor.test(pre$ifng_score, pre$tcell_bulk_score)); print(cor.test(pre$ifng_score, pre$mye_bulk_score))
print(summary(lm(ifng_score~tcell_bulk_score+mye_bulk_score, data=pre)))
sessionInfo()
