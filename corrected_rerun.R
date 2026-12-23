# Corrected rerun: patient regex _2$ fix, explicit levels, Non-responder minus
# Responder, all33 + pre-only limma/fgsea/camera/fry (global Hallmark),
# log gated-cell-count adjustment sensitivity, standardized GSE91061 bulk
# betas, and MCP-counter-LIKE marker scores (MCPcounter package checked;
# if absent these are marker scores, NOT MCP-counter). No originals modified.
options(width=220, stringsAsFactors=FALSE)
suppressPackageStartupMessages({library(limma); library(fgsea)})
sink("corrected_rerun_output.txt", split=TRUE)
cat("Corrected rerun - Posit Cloud Untitled Project\nDate:",format(Sys.time(),"%Y-%m-%d %H:%M:%S %Z"),"\n")
cat("MCPcounter package installed:",requireNamespace("MCPcounter",quietly=TRUE),"\n")
pb <- as.matrix(readRDS("pseudobulk_clean.rds"))
anno <- readRDS("myeloid_gate.rds")$sample_anno
gate <- read.csv("gating_reconciliation_by_sample.csv")
cat("pb dim",paste(dim(pb),collapse="x"),"anno dim",paste(dim(anno),collapse="x"),"gate cols",paste(names(gate),collapse=","),"\n")
anno$timepoint_chr <- ifelse(grepl("^Pre_",anno$sample),"Pre","Post")
anno$patient_old <- sub("_2S$","",sub("^(Pre|Post)_","",anno$sample))
anno$patient <- sub("_2$","",sub("^(Pre|Post)_","",anno$sample))
cat("Patient mapping where old != corrected:\n"); print(anno[anno$patient_old!=anno$patient,c("sample","response","timepoint_chr","patient_old","patient")],row.names=FALSE)
cat("Unique patients old:",length(unique(anno$patient_old))," corrected:",length(unique(anno$patient)),"\n")
print(table(anno$patient,anno$timepoint_chr))
anno$cells <- gate$gated_myeloid_cells[match(anno$sample,gate$sample)]
stopifnot(!any(is.na(anno$cells)), all(anno$cells>0))
anno$log_cells <- log(anno$cells)
anno$response <- factor(anno$response,levels=c("Responder","Non-responder"))
anno$timepoint <- factor(anno$timepoint_chr,levels=c("Pre","Post"))
cat("response class",paste(class(anno$response),collapse=","),"levels",paste(levels(anno$response),collapse="|"),"\n")
cat("timepoint class",paste(class(anno$timepoint),collapse=","),"levels",paste(levels(anno$timepoint),collapse="|"),"\n")
print(table(anno$response,anno$timepoint)); print(anno[,c("sample","response","timepoint","patient","cells","log_cells")],row.names=FALSE)
pb <- pb[,anno$sample,drop=FALSE]
gmt <- readLines("h.all.symbols.gmt"); sp <- strsplit(gmt,"\t")
pathways <- lapply(sp,function(x)x[-c(1,2)]); names(pathways) <- sapply(sp,`[`,1)
ifn <- intersect(pathways[["HALLMARK_INTERFERON_GAMMA_RESPONSE"]],rownames(pb))
idx <- ids2indices(pathways,rownames(pb))
cat("Hallmark pathways",length(pathways),"IFN-gamma present",length(ifn),"\n")
run_model <- function(name,dat,expr,formula,use_block){
  cat("\n====",name,"====\nformula:",deparse(formula)," n=",nrow(dat),"\n")
  design <- model.matrix(formula,data=dat)
  cat("design colnames BEFORE renaming:",paste(colnames(design),collapse=", "),"\n")
  colnames(design) <- sub("^responseResponder$","Responder",sub("^responseNon-responder$","NonResponder",sub("^timepointPost$","Post",colnames(design))))
  cat("design colnames AFTER renaming:",paste(colnames(design),collapse=", "),"\n")
  cont <- makeContrasts(NonResponder_minus_Responder=NonResponder-Responder,levels=design); print(cont)
  corr <- NA; block <- NULL
  if(use_block){dc <- duplicateCorrelation(expr,design,block=dat$patient); corr <- dc$consensus; block <- dat$patient
    cat("duplicateCorrelation block=patient (corrected) consensus:",format(corr,digits=15),"\n")}
  fit <- eBayes(contrasts.fit(lmFit(expr,design,block=block,correlation=if(is.na(corr))NULL else corr),cont))
  deg <- topTable(fit,coef=1,number=Inf,adjust.method="BH",sort.by="none"); deg$gene <- rownames(deg); deg$model <- name
  ranks <- sort(setNames(deg$t,rownames(deg)),decreasing=TRUE); set.seed(42)
  fg <- as.data.frame(fgsea(pathways=pathways,stats=ranks,minSize=15,maxSize=500))
  fg$leadingEdge <- sapply(fg$leadingEdge,paste,collapse=";"); fg$model <- name; fg <- fg[order(fg$padj),]
  cam <- camera(expr,idx,design,contrast=cont[,1],block=block,correlation=if(is.na(corr))NULL else corr)
  cam <- cbind(model=name,pathway=rownames(cam),cam,row.names=NULL)
  fryr <- fry(expr,idx,design,contrast=cont[,1],block=block,correlation=if(is.na(corr))NULL else corr)
  fryr <- cbind(model=name,pathway=rownames(fryr),fryr,row.names=NULL)
  g <- fg[fg$pathway=="HALLMARK_INTERFERON_GAMMA_RESPONSE",]; a <- fg[fg$pathway=="HALLMARK_INTERFERON_ALPHA_RESPONSE",]
  cg <- cam[cam$pathway=="HALLMARK_INTERFERON_GAMMA_RESPONSE",]; frg <- fryr[fryr$pathway=="HALLMARK_INTERFERON_GAMMA_RESPONSE",]
  cat("IFN-gamma median logFC",format(median(deg[ifn,"logFC"]),digits=15),"mean",format(mean(deg[ifn,"logFC"]),digits=15),"\n")
  cat("fgsea IFN-gamma NES",g$NES,"ES",g$ES,"p",g$pval,"padj",g$padj,"size",g$size,"\n")
  cat("fgsea IFN-alpha NES",a$NES,"ES",a$ES,"p",a$pval,"padj",a$padj,"size",a$size,"\n")
  cat("camera IFN-gamma",cg$Direction,"P",cg$PValue,"FDR",cg$FDR,"NGenes",cg$NGenes,"\n")
  cat("fry IFN-gamma",frg$Direction,"P",frg$PValue,"FDR.Mixed",frg$FDR.Mixed,"NGenes",frg$NGenes,"\n")
  cat("Global Hallmark fgsea padj<0.05:",sum(fg$padj<0.05,na.rm=TRUE),"of",nrow(fg)," camera FDR<0.05:",sum(cam$FDR<0.05)," fry FDR.Mixed<0.05:",sum(fryr$FDR.Mixed<0.05),"\n")
  cat("Top 5 fgsea by padj:\n"); print(head(fg[,c("pathway","NES","padj","size")],5),row.names=FALSE)
  summ <- data.frame(model=name,n=nrow(dat),n_Responder=sum(dat$response=="Responder"),n_Non_responder=sum(dat$response=="Non-responder"),
    n_patients=length(unique(dat$patient)),consensus_correlation=corr,median_cells=median(dat$cells),
    ifn_median_logFC=median(deg[ifn,"logFC"]),ifn_mean_logFC=mean(deg[ifn,"logFC"]),
    fgsea_NES=g$NES,fgsea_ES=g$ES,fgsea_pval=g$pval,fgsea_padj=g$padj,fgsea_size=g$size,
    fgsea_alpha_NES=a$NES,fgsea_alpha_padj=a$padj,
    camera_Direction=cg$Direction,camera_PValue=cg$PValue,camera_FDR=cg$FDR,
    fry_Direction=frg$Direction,fry_PValue=frg$PValue,fry_FDR_Mixed=frg$FDR.Mixed,
    hallmark_fgsea_padj_lt_0.05=sum(fg$padj<0.05,na.rm=TRUE),hallmark_camera_FDR_lt_0.05=sum(cam$FDR<0.05),hallmark_fry_FDRMixed_lt_0.05=sum(fryr$FDR.Mixed<0.05))
  list(summary=summ,deg=deg,fgsea=fg,camera=cam,fry=fryr,design=cbind(model=name,dat,design))
}
anno$log_cells_c <- anno$log_cells-mean(anno$log_cells)
pre <- anno[anno$timepoint=="Pre",]; pre$log_cells_c <- pre$log_cells-mean(pre$log_cells)
models <- list(
  run_model("all33_base",anno,pb,~0+response+timepoint,TRUE),
  run_model("all33_logcells",anno,pb,~0+response+timepoint+log_cells_c,TRUE),
  run_model("pre_only_base",pre,pb[,pre$sample,drop=FALSE],~0+response,FALSE),
  run_model("pre_only_logcells",pre,pb[,pre$sample,drop=FALSE],~0+response+log_cells_c,FALSE))
summary_df <- do.call(rbind,lapply(models,`[[`,"summary"))
cat("\n==== PSEUDOBULK SUMMARY (Non-responder minus Responder) ====\n"); print(summary_df,row.names=FALSE)
write.csv(summary_df,"corrected_rerun_summary.csv",row.names=FALSE)
write.csv(do.call(rbind,lapply(models,`[[`,"fgsea")),"corrected_rerun_fgsea_global_hallmark.csv",row.names=FALSE)
write.csv(do.call(rbind,lapply(models,`[[`,"camera")),"corrected_rerun_camera_global_hallmark.csv",row.names=FALSE)
write.csv(do.call(rbind,lapply(models,`[[`,"fry")),"corrected_rerun_fry_global_hallmark.csv",row.names=FALSE)
for(m in models) write.csv(m$deg,paste0("corrected_rerun_deg_",m$summary$model,".csv"),row.names=FALSE)
# rbind designs with differing columns via merge-safe fill
fill_rbind <- function(dfs){cols <- unique(unlist(lapply(dfs,names))); do.call(rbind,lapply(dfs,function(d){for(cc in setdiff(cols,names(d))) d[[cc]] <- NA; d[,cols]}))}
write.csv(fill_rbind(lapply(models,`[[`,"design")),"corrected_rerun_designs.csv",row.names=FALSE)
# ---------- GSE91061 bulk: marker scores + standardized betas ----------
cat("\n==== GSE91061 BULK MARKER SCORES (MCP-counter-like, not MCP-counter unless package present) ====\n")
bulk_anno <- readRDS("GSE91061_annotation_with_scores.rds")
log2fpkm <- as.matrix(readRDS("GSE91061_log2fpkm.rds"))
cat("bulk anno dim",paste(dim(bulk_anno),collapse="x"),"cols",paste(names(bulk_anno),collapse=","),"\n")
cat("log2fpkm dim",paste(dim(log2fpkm),collapse="x"),"range",paste(range(log2fpkm,na.rm=TRUE),collapse="-"),"\n")
markers <- list(
  T_cells=c("CD3D","CD3E","CD3G","CD8A","CD8B","CD4","TRAC","TRBC1","TRBC2"),
  Myeloid_monocytic=c("CD14","CD68","CSF1R","CD163","C1QA","C1QB","C1QC","TYROBP","FCER1G","AIF1","LYZ","S100A8","S100A9"),
  NK_cells=c("NKG7","GNLY","KLRD1","KLRB1","NCAM1","FCGR3A","PRF1","GZMB"),
  B_cells=c("CD19","MS4A1","CD79A","CD79B","CD22","BANK1","MZB1"),
  Fibroblasts=c("COL1A1","COL1A2","COL3A1","DCN","LUM","PDGFRA","FAP","THY1"),
  Endothelial=c("PECAM1","CDH5","VWF","KDR","ENG","ESAM","CLDN5","RAMP2"))
score_mean <- function(genes){g <- intersect(genes,rownames(log2fpkm)); list(score=colMeans(log2fpkm[g,,drop=FALSE],na.rm=TRUE),present=g,missing=setdiff(genes,g))}
marker_info <- do.call(rbind,lapply(names(markers),function(nm){s <- score_mean(markers[[nm]])
  data.frame(cell_type=nm,n_markers=length(markers[[nm]]),n_present=length(s$present),present=paste(s$present,collapse=";"),missing=paste(s$missing,collapse=";"))}))
print(marker_info,row.names=FALSE)
scores <- data.frame(sample=colnames(log2fpkm),stringsAsFactors=FALSE)
for(nm in names(markers)) scores[[paste0("marker_",nm)]] <- score_mean(markers[[nm]])$score[scores$sample]
ifn_bulk <- intersect(pathways[["HALLMARK_INTERFERON_GAMMA_RESPONSE"]],rownames(log2fpkm))
scores$ifng_score_recomputed <- colMeans(log2fpkm[ifn_bulk,,drop=FALSE],na.rm=TRUE)[scores$sample]
cat("IFN-gamma genes present in log2fpkm:",length(ifn_bulk),"\n")
# align annotation: find sample-id column matching log2fpkm colnames
id_col <- NULL; for(cc in names(bulk_anno)) if(mean(as.character(bulk_anno[[cc]]) %in% colnames(log2fpkm))>0.8) id_col <- cc
cat("bulk annotation id column:",id_col,"\n"); print(head(bulk_anno,3))
bulk <- merge(bulk_anno,scores,by.x=id_col,by.y="sample",all.y=FALSE)
# response / visit columns (case-insensitive search)
find_col <- function(pat){h <- grep(pat,names(bulk),ignore.case=TRUE,value=TRUE); if(length(h)) h[1] else NA}
visit_col <- find_col("visit"); resp_col <- find_col("^response"); if(is.na(resp_col)) resp_col <- find_col("response")
cat("visit_col",visit_col,"resp_col",resp_col,"\n")
print(table(bulk[[visit_col]],bulk[[resp_col]],useNA="ifany"))
bulk_pre <- bulk[grepl("^Pre",as.character(bulk[[visit_col]]),ignore.case=TRUE) & as.character(bulk[[resp_col]]) %in% c("PRCR","PD","SD"),]
bulk_pre$responder_binary <- as.integer(as.character(bulk_pre[[resp_col]])=="PRCR")
bulk_pre$nonresponder_binary <- 1-bulk_pre$responder_binary
cat("bulk pre n",nrow(bulk_pre)," responders(PRCR)",sum(bulk_pre$responder_binary)," non-responders(PD/SD)",sum(bulk_pre$nonresponder_binary),"\n")
score_cols <- c("ifng_score_recomputed",paste0("marker_",names(markers)))
group_means <- aggregate(bulk_pre[,score_cols],by=list(response=bulk_pre[[resp_col]],nonresponder_binary=bulk_pre$nonresponder_binary),mean)
cat("Bulk pre group means:\n"); print(group_means,row.names=FALSE)
cors <- data.frame(score=score_cols,pearson_r_with_ifng=sapply(score_cols,function(cc)cor(bulk_pre$ifng_score_recomputed,bulk_pre[[cc]])),
  spearman_r_with_ifng=sapply(score_cols,function(cc)cor(bulk_pre$ifng_score_recomputed,bulk_pre[[cc]],method="spearman")))
cat("Correlations with IFN-gamma score (pre):\n"); print(cors,row.names=FALSE)
std_beta_table <- function(fit,dat,model_name){
  co <- summary(fit)$coefficients; y <- model.response(model.frame(fit))
  data.frame(model=model_name,term=rownames(co),estimate=co[,1],std_error=co[,2],t=co[,3],p_value=co[,4],
    standardized_beta=ifelse(rownames(co)=="(Intercept)",NA,co[,1]*sapply(rownames(co),function(tm)if(tm %in% names(dat)) sd(dat[[tm]]) else NA)/sd(y)),
    n=nobs(fit),r_squared=summary(fit)$r.squared,adj_r_squared=summary(fit)$adj.r.squared,row.names=NULL)}
# standardized outcome + continuous predictors; binary left 0/1 (beta = SD of outcome)
zb <- bulk_pre; zb$z_ifng <- as.numeric(scale(zb$ifng_score_recomputed))
for(cc in paste0("marker_",names(markers))) zb[[paste0("z_",cc)]] <- as.numeric(scale(zb[[cc]]))
bulk_fits <- list(
  bulk_unadj=lm(ifng_score_recomputed~nonresponder_binary,data=bulk_pre),
  bulk_T_myeloid_adj=lm(ifng_score_recomputed~nonresponder_binary+marker_T_cells+marker_Myeloid_monocytic,data=bulk_pre),
  bulk_all_markers_adj=lm(ifng_score_recomputed~nonresponder_binary+marker_T_cells+marker_Myeloid_monocytic+marker_NK_cells+marker_B_cells+marker_Fibroblasts+marker_Endothelial,data=bulk_pre),
  bulk_unadj_stdY=lm(z_ifng~nonresponder_binary,data=zb),
  bulk_T_myeloid_adj_std=lm(z_ifng~nonresponder_binary+z_marker_T_cells+z_marker_Myeloid_monocytic,data=zb),
  bulk_all_markers_adj_std=lm(z_ifng~nonresponder_binary+z_marker_T_cells+z_marker_Myeloid_monocytic+z_marker_NK_cells+z_marker_B_cells+z_marker_Fibroblasts+z_marker_Endothelial,data=zb))
bulk_betas <- do.call(rbind,Map(function(f,nm)std_beta_table(f,if(grepl("_std",nm))zb else bulk_pre,nm),bulk_fits,names(bulk_fits)))
cat("Bulk betas (nonresponder_binary: PD/SD=1 vs PRCR=0; standardized_beta = beta*sd(x)/sd(y)):\n"); print(bulk_betas,row.names=FALSE)
write.csv(marker_info,"corrected_rerun_marker_definitions.csv",row.names=FALSE)
write.csv(bulk,"corrected_rerun_bulk_marker_scores_all.csv",row.names=FALSE)
write.csv(bulk_pre,"corrected_rerun_bulk_marker_scores_pre.csv",row.names=FALSE)
write.csv(group_means,"corrected_rerun_bulk_group_means_pre.csv",row.names=FALSE)
write.csv(cors,"corrected_rerun_bulk_correlations_pre.csv",row.names=FALSE)
write.csv(bulk_betas,"corrected_rerun_bulk_standardized_betas.csv",row.names=FALSE)
cat("\nsessionInfo:\n"); print(sessionInfo()); sink()
zip_files <- c("corrected_rerun.R","corrected_rerun_output.txt","corrected_rerun_summary.csv",
 "corrected_rerun_fgsea_global_hallmark.csv","corrected_rerun_camera_global_hallmark.csv","corrected_rerun_fry_global_hallmark.csv",
 paste0("corrected_rerun_deg_",summary_df$model,".csv"),"corrected_rerun_designs.csv",
 "corrected_rerun_marker_definitions.csv","corrected_rerun_bulk_marker_scores_all.csv","corrected_rerun_bulk_marker_scores_pre.csv",
 "corrected_rerun_bulk_group_means_pre.csv","corrected_rerun_bulk_correlations_pre.csv","corrected_rerun_bulk_standardized_betas.csv")
if(file.exists("corrected_rerun_export.zip")) file.remove("corrected_rerun_export.zip")
utils::zip("corrected_rerun_export.zip",zip_files)
cat("Wrote",paste(c(zip_files,"corrected_rerun_export.zip"),collapse=", "),"\n"); print(summary_df); print(bulk_betas)
