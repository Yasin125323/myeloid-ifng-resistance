# Rerun proving contrast direction: Non-responder minus Responder.
# Loads pseudobulk_clean.rds and myeloid_gate.rds$sample_anno only as inputs;
# does not modify any original file. Explicit factor levels are set before
# model.matrix(), and design colnames are printed BEFORE any renaming.
# Contrast: NonResponder - Responder (all 33: ~0+response+timepoint with
# duplicateCorrelation block=patient; pre-only: ~0+response, n=12).
options(width=220, stringsAsFactors=FALSE)
suppressPackageStartupMessages({library(limma); library(fgsea)})
sink("rerun_direction_proof_output.txt", split=TRUE)
cat("Rerun direction proof - Posit Cloud Untitled Project\n")
cat("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n\n")
pb_raw <- readRDS("pseudobulk_clean.rds")
anno_raw <- readRDS("myeloid_gate.rds")$sample_anno
cat("pseudobulk_clean.rds class:", paste(class(pb_raw),collapse=","), " dim:", paste(dim(pb_raw),collapse="x"), "\n")
cat("myeloid_gate.rds$sample_anno class:", paste(class(anno_raw),collapse=","), " dim:", paste(dim(anno_raw),collapse="x"), "\n")
cat("sample_anno columns:", paste(names(anno_raw),collapse=","), "\n")
for (nm in names(anno_raw)) {
  x <- anno_raw[[nm]]
  cat("sample_anno$", nm, " class:", paste(class(x),collapse=","), " levels:",
      if (is.factor(x)) paste(levels(x),collapse="|") else "<not a factor>",
      " unique:", paste(sort(unique(as.character(x))),collapse="|"), "\n", sep="")
}
print(anno_raw)
anno <- anno_raw
anno$timepoint <- ifelse(grepl("^Pre_", anno$sample), "Pre", "Post")
anno$patient <- sub("_2S$", "", sub("^(Pre|Post)_", "", anno$sample))
cat("\nDerived timepoint class:", class(anno$timepoint), " unique:", paste(sort(unique(anno$timepoint)),collapse="|"), "\n")
cat("Derived patient unique:", paste(sort(unique(anno$patient)),collapse=","), "\n")
# --- What implicit (character) coding would do, as in the original script ---
design_implicit <- model.matrix(~0+response+timepoint, data=anno)
cat("\nIMPLICIT character coding design colnames BEFORE renaming:", paste(colnames(design_implicit),collapse=", "), "\n")
cat("Original script then renamed them to: Responder, NonResponder, Post\n")
cat("So implicit column 1 (responseNon-responder) was labelled 'Responder' and\n")
cat("implicit column 2 (responseResponder) was labelled 'NonResponder': swapped.\n")
# --- Explicit factor levels (the rerun) ---
anno$response <- factor(anno$response, levels=c("Responder","Non-responder"))
anno$timepoint <- factor(anno$timepoint, levels=c("Pre","Post"))
cat("\nEXPLICIT anno$response class:", paste(class(anno$response),collapse=","), " levels:", paste(levels(anno$response),collapse="|"), "\n")
cat("EXPLICIT anno$timepoint class:", paste(class(anno$timepoint),collapse=","), " levels:", paste(levels(anno$timepoint),collapse="|"), "\n")
cat("Table response x timepoint:\n"); print(table(anno$response, anno$timepoint))
cat("Table patient x timepoint:\n"); print(table(anno$patient, anno$timepoint))
pb <- as.matrix(pb_raw)
stopifnot(setequal(colnames(pb), anno$sample))
pb <- pb[, anno$sample, drop=FALSE]
cat("pb matrix dim:", paste(dim(pb),collapse="x"), " colnames identical to anno$sample:", identical(colnames(pb), anno$sample), "\n")
gmt <- readLines("h.all.symbols.gmt")
pathways <- lapply(strsplit(gmt, "\t"), function(x) x[-c(1,2)])
names(pathways) <- sapply(strsplit(gmt, "\t"), `[`, 1)
ifn_name <- "HALLMARK_INTERFERON_GAMMA_RESPONSE"
ifn_genes <- pathways[[ifn_name]]
ifn_present <- intersect(ifn_genes, rownames(pb))
cat("Hallmark pathways:", length(pathways), " IFN-gamma genes in GMT:", length(ifn_genes),
    " present in pseudobulk:", length(ifn_present), "\n")
idx <- ids2indices(pathways, rownames(pb))
run_fgsea <- function(deg) {
  ranks <- sort(setNames(deg$t, rownames(deg)), decreasing=TRUE)
  set.seed(42)
  fg <- fgsea(pathways=pathways, stats=ranks, minSize=15, maxSize=500)
  fg <- as.data.frame(fg)
  fg$leadingEdge <- sapply(fg$leadingEdge, paste, collapse=";")
  fg[order(fg$padj), ]
}
extract_row <- function(tab, pathway=ifn_name) {
  r <- tab[rownames(tab)==pathway, , drop=FALSE]
  if (nrow(r)==0 && "pathway" %in% names(tab)) r <- tab[tab$pathway==pathway, , drop=FALSE]
  r
}
# ================= ALL 33 =================
cat("\n================ ALL 33 SAMPLES ================\n")
design <- model.matrix(~0+response+timepoint, data=anno)
cat("design formula: ~0+response+timepoint\n")
cat("design colnames BEFORE renaming:", paste(colnames(design),collapse=", "), "\n")
stopifnot(identical(colnames(design), c("responseResponder","responseNon-responder","timepointPost")))
print(head(cbind(anno, design), 40))
colnames(design) <- c("Responder","NonResponder","Post")
cat("design colnames AFTER renaming (same order):", paste(colnames(design),collapse=", "), "\n")
cont <- makeContrasts(NonResponder_minus_Responder = NonResponder - Responder, levels=design)
cat("contrast matrix (Non-responder minus Responder):\n"); print(cont)
corfit <- duplicateCorrelation(pb, design, block=anno$patient)
cat("duplicateCorrelation block=patient consensus correlation:", format(corfit$consensus, digits=15), "\n")
fit <- lmFit(pb, design, block=anno$patient, correlation=corfit$consensus)
fit2 <- eBayes(contrasts.fit(fit, cont))
deg <- topTable(fit2, coef="NonResponder_minus_Responder", number=Inf, adjust.method="BH", sort.by="none")
deg$gene <- rownames(deg)
cat("limma deg dim:", paste(dim(deg),collapse="x"), "\n")
med_all <- median(deg[ifn_present,"logFC"]); mean_all <- mean(deg[ifn_present,"logFC"])
cat("IFN-gamma median logFC (Non-responder - Responder, all33):", format(med_all,digits=15), "\n")
cat("IFN-gamma mean logFC (all33):", format(mean_all,digits=15), "\n")
fg_all <- run_fgsea(deg)
cat("fgsea IFN-gamma (all33):\n"); print(extract_row(fg_all)[,c("pathway","pval","padj","log2err","ES","NES","size")], row.names=FALSE)
cat("fgsea IFN-alpha (all33, context):\n"); print(extract_row(fg_all,"HALLMARK_INTERFERON_ALPHA_RESPONSE")[,c("pathway","pval","padj","ES","NES","size")], row.names=FALSE)
cam_all <- camera(pb, idx, design, contrast=cont[,1], block=anno$patient, correlation=corfit$consensus)
cat("camera IFN-gamma (all33):\n"); print(extract_row(cam_all))
fry_all <- fry(pb, idx, design, contrast=cont[,1], block=anno$patient, correlation=corfit$consensus)
cat("fry IFN-gamma (all33):\n"); print(extract_row(fry_all))
# Original implicit labelling, for sign-flip proof only
design_orig <- design_implicit; colnames(design_orig) <- c("Responder","NonResponder","Post")
cont_orig <- makeContrasts(NonResponder_minus_Responder = NonResponder - Responder, levels=design_orig)
fit_orig <- eBayes(contrasts.fit(lmFit(pb, design_orig, block=anno$patient, correlation=corfit$consensus), cont_orig))
deg_orig <- topTable(fit_orig, coef=1, number=Inf, adjust.method="BH", sort.by="none")
med_orig <- median(deg_orig[ifn_present,"logFC"])
cat("IFN-gamma median logFC under ORIGINAL implicit labelling (labelled NonResponder-Responder):", format(med_orig,digits=15), "\n")
cat("Sum of explicit + original-labelled medians (should be ~0 if pure sign flip):", format(med_all+med_orig,digits=15), "\n")
# ================= PRE-ONLY =================
cat("\n================ PRE-ONLY ================\n")
keep <- anno$timepoint=="Pre"
anno_pre <- anno[keep, ]; pb_pre <- pb[, keep, drop=FALSE]
anno_pre$response <- factor(anno_pre$response, levels=c("Responder","Non-responder"))
anno_pre$timepoint <- factor(anno_pre$timepoint, levels=c("Pre","Post"))
cat("pre-only n:", nrow(anno_pre), " samples:", paste(anno_pre$sample,collapse=","), "\n")
cat("pre-only response class:", paste(class(anno_pre$response),collapse=","), " levels:", paste(levels(anno_pre$response),collapse="|"), "\n")
print(table(anno_pre$response))
design_pre <- model.matrix(~0+response, data=anno_pre)
cat("design_pre formula: ~0+response\n")
cat("design_pre colnames BEFORE renaming:", paste(colnames(design_pre),collapse=", "), "\n")
stopifnot(identical(colnames(design_pre), c("responseResponder","responseNon-responder")))
print(cbind(anno_pre, design_pre))
colnames(design_pre) <- c("Responder","NonResponder")
cat("design_pre colnames AFTER renaming (same order):", paste(colnames(design_pre),collapse=", "), "\n")
cont_pre <- makeContrasts(NonResponder_minus_Responder = NonResponder - Responder, levels=design_pre)
cat("contrast_pre matrix:\n"); print(cont_pre)
fit_pre <- eBayes(contrasts.fit(lmFit(pb_pre, design_pre), cont_pre))
deg_pre <- topTable(fit_pre, coef="NonResponder_minus_Responder", number=Inf, adjust.method="BH", sort.by="none")
deg_pre$gene <- rownames(deg_pre)
med_pre <- median(deg_pre[ifn_present,"logFC"]); mean_pre <- mean(deg_pre[ifn_present,"logFC"])
cat("IFN-gamma median logFC (Non-responder - Responder, pre-only):", format(med_pre,digits=15), "\n")
cat("IFN-gamma mean logFC (pre-only):", format(mean_pre,digits=15), "\n")
fg_pre <- run_fgsea(deg_pre)
cat("fgsea IFN-gamma (pre-only):\n"); print(extract_row(fg_pre)[,c("pathway","pval","padj","log2err","ES","NES","size")], row.names=FALSE)
cat("fgsea IFN-alpha (pre-only, context):\n"); print(extract_row(fg_pre,"HALLMARK_INTERFERON_ALPHA_RESPONSE")[,c("pathway","pval","padj","ES","NES","size")], row.names=FALSE)
cam_pre <- camera(pb_pre, idx, design_pre, contrast=cont_pre[,1])
cat("camera IFN-gamma (pre-only):\n"); print(extract_row(cam_pre))
fry_pre <- fry(pb_pre, idx, design_pre, contrast=cont_pre[,1])
cat("fry IFN-gamma (pre-only):\n"); print(extract_row(fry_pre))
# ================= SUMMARY + FILES =================
mk <- function(scope,n,nr,nnr,cons,med,meanv,fg,cam,fry) {
  f <- extract_row(fg); ca <- extract_row(cam); fr <- extract_row(fry)
  data.frame(scope=scope, contrast="Non-responder minus Responder", n=n, n_Responder=nr, n_Non_responder=nnr,
    duplicateCorrelation_consensus=cons, ifn_genes_present=length(ifn_present),
    ifn_median_logFC=med, ifn_mean_logFC=meanv,
    fgsea_ES=f$ES, fgsea_NES=f$NES, fgsea_pval=f$pval, fgsea_padj=f$padj, fgsea_log2err=f$log2err, fgsea_size=f$size,
    camera_NGenes=ca$NGenes, camera_Direction=ca$Direction, camera_PValue=ca$PValue, camera_FDR=ca$FDR,
    fry_NGenes=fr$NGenes, fry_Direction=fr$Direction, fry_PValue=fr$PValue,
    fry_FDR_Mixed=if("FDR.Mixed" %in% names(fr)) fr$FDR.Mixed else NA,
    fry_FDR_Directional=if("FDR.Directional" %in% names(fr)) fr$FDR.Directional else NA,
    row.names=NULL)
}
summary_df <- rbind(
  mk("all33", nrow(anno), sum(anno$response=="Responder"), sum(anno$response=="Non-responder"), corfit$consensus, med_all, mean_all, fg_all, cam_all, fry_all),
  mk("pre_only", nrow(anno_pre), sum(anno_pre$response=="Responder"), sum(anno_pre$response=="Non-responder"), NA, med_pre, mean_pre, fg_pre, cam_pre, fry_pre))
cat("\n================ SUMMARY ================\n")
print(summary_df, row.names=FALSE)
cat("\nDirection reading: positive logFC/NES/Direction=Up means higher in Non-responder than Responder; negative/Down means lower in Non-responder (higher in Responder).\n")
write.csv(summary_df, "rerun_direction_proof_summary.csv", row.names=FALSE)
write.csv(deg, "rerun_direction_proof_deg_all33.csv", row.names=FALSE)
write.csv(deg_pre, "rerun_direction_proof_deg_pre_only.csv", row.names=FALSE)
write.csv(fg_all, "rerun_direction_proof_fgsea_all33.csv", row.names=FALSE)
write.csv(fg_pre, "rerun_direction_proof_fgsea_pre_only.csv", row.names=FALSE)
write.csv(cbind(pathway=rownames(cam_all), cam_all), "rerun_direction_proof_camera_all33.csv", row.names=FALSE)
write.csv(cbind(pathway=rownames(cam_pre), cam_pre), "rerun_direction_proof_camera_pre_only.csv", row.names=FALSE)
write.csv(cbind(pathway=rownames(fry_all), fry_all), "rerun_direction_proof_fry_all33.csv", row.names=FALSE)
write.csv(cbind(pathway=rownames(fry_pre), fry_pre), "rerun_direction_proof_fry_pre_only.csv", row.names=FALSE)
write.csv(cbind(anno, design), "rerun_direction_proof_design_all33.csv", row.names=FALSE)
write.csv(cbind(anno_pre, design_pre), "rerun_direction_proof_design_pre_only.csv", row.names=FALSE)
cat("\nsessionInfo:\n"); print(sessionInfo())
sink()
zip_files <- c("rerun_direction_proof.R","rerun_direction_proof_output.txt","rerun_direction_proof_summary.csv",
  "rerun_direction_proof_deg_all33.csv","rerun_direction_proof_deg_pre_only.csv",
  "rerun_direction_proof_fgsea_all33.csv","rerun_direction_proof_fgsea_pre_only.csv",
  "rerun_direction_proof_camera_all33.csv","rerun_direction_proof_camera_pre_only.csv",
  "rerun_direction_proof_fry_all33.csv","rerun_direction_proof_fry_pre_only.csv",
  "rerun_direction_proof_design_all33.csv","rerun_direction_proof_design_pre_only.csv")
if (file.exists("rerun_direction_proof_export.zip")) file.remove("rerun_direction_proof_export.zip")
utils::zip("rerun_direction_proof_export.zip", zip_files)
cat("Wrote:", paste(c(zip_files,"rerun_direction_proof_export.zip"),collapse=", "), "\n")
print(summary_df)
