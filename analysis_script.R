# Full analysis pipeline: myeloid IFN-gamma in immunotherapy resistance
# Discovery: GSE120575; Validation: GSE91061
# Run in R 4.6.2 with limma, fgsea

# --- STEP 1: Download files ---
# GSE120575_patient_ID_single_cells.txt.gz
# GSE120575_Sade_Feldman_melanoma_single_cells_TPM_GEO.txt.gz
# GSE91061_fpkm.csv.gz
# GSE91061_series_matrix.txt.gz
# h.all.symbols.gmt
# Homo_sapiens.gene_info.gz

# --- STEP 2: Metadata and marker extraction ---
# See session history / README for exact commands
# Core objects: cell_meta, marker_mat, score_diff, mye_flag

# --- STEP 3: Pseudobulk via awk ---
# See make_pseudobulk.awk

# --- STEP 4: limma differential expression ---
library(limma)
pb <- readRDS('pseudobulk_clean.rds')
anno <- readRDS('myeloid_gate.rds')$sample_anno
anno$timepoint <- ifelse(grepl('^Pre_', anno$sample), 'Pre', 'Post')
anno$patient <- sub('_2$', '', sub('^(Pre|Post)_', '', anno$sample))
design <- model.matrix(~ 0 + response + timepoint, data = anno)
colnames(design) <- c('Responder', 'NonResponder', 'Post')
corfit <- duplicateCorrelation(pb, design, block = anno$patient)
fit <- lmFit(pb, design, block = anno$patient, correlation = corfit$consensus)
cont <- makeContrasts(NonResponder_vs_Responder = NonResponder - Responder, levels = design)
fit2 <- eBayes(contrasts.fit(fit, cont))
deg <- topTable(fit2, coef = 'NonResponder_vs_Responder', number = Inf, adjust.method = 'BH')

# --- STEP 5: fgsea ---
library(fgsea)
gmt_lines <- readLines('h.all.symbols.gmt')
pathways <- setNames(lapply(strsplit(gmt_lines, '\t', fixed = TRUE), function(x) x[-c(1, 2)]), sapply(strsplit(gmt_lines, '\t', fixed = TRUE), `[`, 1))
ranks <- sort(setNames(deg$t, rownames(deg)), decreasing = TRUE)
set.seed(42)
fg <- fgsea(pathways, ranks, minSize = 15, maxSize = 500)

# --- STEP 6: GSE91061 validation ---
# See README and Table_S3/S4 for exact outputs

