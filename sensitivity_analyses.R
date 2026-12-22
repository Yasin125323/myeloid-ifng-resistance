# Sensitivity analyses: P4 both arms, pre-only, weighting, Post_P28, bulk markers/108, camera/fry
suppressPackageStartupMessages(library(limma))
set.seed(20261222)
auc_fn <- function(y, s){ r <- rank(s); n1 <- sum(y==1); n0 <- sum(y==0); (sum(r[y==1]) - n1*(n1+1)/2)/(n1*n0) }
gmt <- readLines('h.all.symbols.gmt')
pathways <- lapply(strsplit(gmt, '\t'), function(z) z[-c(1,2)])
names(pathways) <- sapply(strsplit(gmt, '\t'), function(z) z[1])
pb <- as.matrix(readRDS('pseudobulk_clean.rds'))
sa <- read.delim('sample_anno.tsv', stringsAsFactors=FALSE)
sa <- sa[match(colnames(pb), sa[['sample']]),]
meta <- data.frame(sample=sa[['sample']], response=sa[['response']], stringsAsFactors=FALSE)
meta[['timepoint']] <- sub('_.*','',meta[['sample']])
meta[['patient']] <- sub('^(Pre|Post)_(P[0-9]+).*','\\2',meta[['sample']])
gc <- read.csv('gating_reconciliation_by_sample.csv', stringsAsFactors=FALSE)
meta[['cells']] <- gc[['gated_myeloid_cells']][match(meta[['sample']], gc[['sample']])]
pp <- readRDS('pseudobulk_pre_patient.rds')
pb_pre <- as.matrix(pp[['pb']]); anno_pre <- pp[['anno']]
meta_pre <- data.frame(sample=paste0('Pre_',colnames(pb_pre)), response=anno_pre[['response']][match(colnames(pb_pre), anno_pre[['patient']])], timepoint='Pre', patient=colnames(pb_pre), cells=gc[['gated_myeloid_cells']][match(paste0('Pre_',colnames(pb_pre)), gc[['sample']])], stringsAsFactors=FALSE)
results <- list(); cam_all <- list(); fry_all <- list(); designs <- c()
run_scen <- function(name, expr, m, weights=NULL){
  m[['response']] <- factor(m[['response']], levels=c('Non-responder','Responder'))
  design <- model.matrix(~response, data=m); rownames(design) <- m[['sample']]
  designs <<- c(designs, paste0('## ',name), paste(capture.output(print(cbind(m, design))), collapse='\n'), '')
  idx <- ids2indices(pathways, rownames(expr))
  block <- NULL; corr <- NA; note <- 'no block'
  if(any(duplicated(m[['patient']])) ){
    dc <- tryCatch(duplicateCorrelation(expr, design, block=m[['patient']], weights=weights), error=function(e) NULL)
    if(!is.null(dc)){ block <- m[['patient']]; corr <- dc[['consensus.correlation']]; note <- 'duplicateCorrelation block=patient' }
  }
  fit <- lmFit(expr, design, weights=weights, block=block, correlation=if(is.na(corr)) NULL else corr)
  fit <- eBayes(fit, trend=TRUE)
  tt <- topTable(fit, coef=2, number=Inf, sort.by='none')
  cam <- tryCatch(camera(expr, idx, design, contrast=2, weights=weights, block=block, correlation=if(is.na(corr)) NULL else corr), error=function(e) camera(expr, idx, design, contrast=2, weights=weights))
  fryr <- tryCatch(fry(expr, idx, design, contrast=2, weights=weights, block=block, correlation=if(is.na(corr)) NULL else corr), error=function(e) fry(expr, idx, design, contrast=2, weights=weights))
  cam_out <- data.frame(scenario=name, pathway=rownames(cam), cam, row.names=NULL, check.names=FALSE)
  fry_out <- data.frame(scenario=name, pathway=rownames(fryr), fryr, row.names=NULL, check.names=FALSE)
  cam_all[[name]] <<- cam_out; fry_all[[name]] <<- fry_out
  getrow <- function(df, pw) df[df[['pathway']]==pw,]
  gcam <- getrow(cam_out,'HALLMARK_INTERFERON_GAMMA_RESPONSE'); acam <- getrow(cam_out,'HALLMARK_INTERFERON_ALPHA_RESPONSE')
  gfry <- getrow(fry_out,'HALLMARK_INTERFERON_GAMMA_RESPONSE'); afry <- getrow(fry_out,'HALLMARK_INTERFERON_ALPHA_RESPONSE')
  ifng <- intersect(pathways[['HALLMARK_INTERFERON_GAMMA_RESPONSE']], rownames(tt))
  row <- data.frame(scenario=name, n=nrow(m), n_responder=sum(m[['response']]=='Responder'), n_nonresponder=sum(m[['response']]=='Non-responder'), n_patients=length(unique(m[['patient']])), total_gated_cells=sum(m[['cells']], na.rm=TRUE), weighted=if(is.null(weights)) 'none' else 'yes', block_note=note, consensus_correlation=corr,
                    ifng_median_logFC=median(tt[ifng,'logFC']), ifng_mean_logFC=mean(tt[ifng,'logFC']), deg_fdr05=sum(tt[['adj.P.Val']]<0.05),
                    camera_gamma_direction=gcam[['Direction']], camera_gamma_p=gcam[['PValue']], camera_gamma_fdr=gcam[['FDR']], camera_alpha_p=acam[['PValue']], camera_alpha_fdr=acam[['FDR']],
                    fry_gamma_direction=gfry[['Direction']], fry_gamma_p=gfry[['PValue']], fry_gamma_fdr=gfry[['FDR']], fry_alpha_p=afry[['PValue']], fry_alpha_fdr=afry[['FDR']], stringsAsFactors=FALSE)
  results[[name]] <<- row; cat(name, 'n=',nrow(m),' camGammaFDR=',gcam[['FDR']],' fryGammaFDR=',gfry[['FDR']],'\n', sep='')
}
sub_pb <- function(keep) list(expr=pb[,keep,drop=FALSE], m=meta[keep,])
allk <- rep(TRUE,nrow(meta))
run_scen('baseline_all33_as_labeled', pb, meta)
k <- meta[['patient']]!='P4'; run_scen('exclude_P4_all', pb[,k], meta[k,])
m2 <- meta; m2[['response']][m2[['patient']]=='P4'] <- 'Responder'; run_scen('relabel_P4_both_Responder', pb, m2)
m2 <- meta; m2[['response']][m2[['patient']]=='P4'] <- 'Non-responder'; run_scen('relabel_P4_both_Nonresponder', pb, m2)
k <- meta[['timepoint']]=='Pre'; run_scen('pre_only_samples', pb[,k], meta[k,])
k <- meta[['timepoint']]=='Pre' & meta[['patient']]!='P4'; run_scen('pre_only_exclude_P4', pb[,k], meta[k,])
run_scen('pre_patient12_as_is', pb_pre, meta_pre)
k <- meta_pre[['patient']]!='P4'; run_scen('pre_patient_exclude_P4', pb_pre[,k], meta_pre[k,])
m2 <- meta_pre; m2[['response']][m2[['patient']]=='P4'] <- 'Responder'; run_scen('pre_patient_relabel_P4_Responder', pb_pre, m2)
run_scen('cell_count_weighted_all33', pb, meta, weights=meta[['cells']])
run_scen('sqrt_cell_count_weighted_all33', pb, meta, weights=sqrt(meta[['cells']]))
k <- meta[['timepoint']]=='Pre'; run_scen('pre_only_cell_count_weighted', pb[,k], meta[k,], weights=meta[['cells']][k])
k <- meta[['sample']]!='Post_P28'; run_scen('exclude_Post_P28', pb[,k], meta[k,])
k <- !meta[['sample']] %in% c('Post_P28','Post_P28_2'); run_scen('exclude_Post_P28_and_P28_2', pb[,k], meta[k,])
k <- meta[['patient']]!='P28'; run_scen('exclude_patient_P28_all', pb[,k], meta[k,])
k <- meta[['patient']]!='P4' & !meta[['sample']] %in% c('Post_P28','Post_P28_2'); run_scen('exclude_P4_and_PostP28dup', pb[,k], meta[k,])
sens <- do.call(rbind, results); write.csv(sens,'sensitivity_summary.csv',row.names=FALSE)
write.csv(do.call(rbind,cam_all),'sensitivity_camera_tables.csv',row.names=FALSE)
write.csv(do.call(rbind,fry_all),'sensitivity_fry_tables.csv',row.names=FALSE)
writeLines(designs,'sensitivity_designs.txt')
# Bulk GSE91061 marker lists and 108 rule
a9 <- readRDS('GSE91061_annotation_with_scores.rds')
fpkm <- as.matrix(readRDS('GSE91061_log2fpkm.rds'))
pre <- a9[a9[['visit']]=='Pre' & a9[['response_binary']] %in% c('Responder','Non-responder'),]
y <- ifelse(pre[['response_binary']]=='Responder',1,0); geo <- pre[['sample']]
ifng200 <- pathways[['HALLMARK_INTERFERON_GAMMA_RESPONSE']]
present <- intersect(ifng200, rownames(fpkm))
le <- readRDS('leading_edges_IFN.rds')
lists <- list(mye_bulk10=c('CD14','CD68','CSF1R','CD163','C1QA','C1QB','C1QC','TYROBP','FCER1G','AIF1'),
              tcell_bulk10=c('CD3D','CD3E','CD3G','CD8A','CD8B','CD4','TRAC','TRBC1','TRBC2','GZMK'),
              mye18=c('TYROBP','MSR1','LYZ','CD86','CD68','S100A8','FCER1G','C1QC','S100A9','ITGAM','CD14','C1QB','C1QA','CD163','CSF1R','FCGR3A','HLA-DRA','AIF1'),
              lym12=c('CD4','CD79A','NKG7','GNLY','KLRD1','CD8A','MS4A1','CD3D','MZB1','CD19','CD3E','TRAC'),
              core5=c('CD14','CD68','CSF1R','CD163','LYZ'),
              ifng_present=present, ifng_leading104=intersect(le[['gamma']],rownames(fpkm)),
              ifng_top108_mean=names(sort(rowMeans(fpkm[present,geo,drop=FALSE]),decreasing=TRUE))[1:108],
              ifng_top108_variance=names(sort(apply(fpkm[present,geo,drop=FALSE],1,var),decreasing=TRUE))[1:108],
              ifng_mean_gt1=present[rowMeans(fpkm[present,geo,drop=FALSE])>1],
              ifng_mean_gt2=present[rowMeans(fpkm[present,geo,drop=FALSE])>2],
              ifng_detected_half=present[rowMeans(fpkm[present,geo,drop=FALSE]>0)>=0.5])
bulk_rows <- lapply(names(lists), function(nm){ g <- intersect(lists[[nm]],rownames(fpkm)); s <- colMeans(fpkm[g,geo,drop=FALSE]); data.frame(score=nm,n_genes_listed=length(lists[[nm]]),n_genes_present=length(g),genes=paste(g,collapse=';'),n_pre=length(y),n_responder=sum(y),auc=auc_fn(y,s),wilcox_p=wilcox.test(s~y)[['p.value']],mean_responder=mean(s[y==1]),mean_nonresponder=mean(s[y==0]),cor_ifng_score=cor(s,pre[['ifng_score']]),cor_mye_bulk=cor(s,pre[['mye_bulk_score']]),cor_tcell_bulk=cor(s,pre[['tcell_bulk_score']]),stringsAsFactors=FALSE) })
bulk <- do.call(rbind,bulk_rows); write.csv(bulk,'sensitivity_bulk_marker_scores.csv',row.names=FALSE)
fit_bulk <- lm(ifng_score ~ response_binary + mye_bulk_score + tcell_bulk_score, data=pre)
lines <- c('Sensitivity analyses - Posit Untitled Project', paste0('Date: ',Sys.time()), '', 'P4: Pre_P4 Non-responder (110 gated cells), Post_P4 Responder (16 gated cells) - patient in both arms as labeled.', 'Post_P28: 352 gated cells; Post_P28_2: 96; Pre_P28 excluded from pseudobulk (6 gated cells).', '', 'Pseudobulk scenarios (see sensitivity_summary.csv):', capture.output(print(sens, row.names=FALSE)), '', 'Bulk GSE91061 Pre marker/108 scores (see sensitivity_bulk_marker_scores.csv):', capture.output(print(bulk[,c('score','n_genes_present','auc','wilcox_p','cor_ifng_score')], row.names=FALSE)), '', paste0('IFN-gamma Hallmark genes listed=',length(ifng200),' present in bulk=',length(present),' missing=',paste(setdiff(ifng200,rownames(fpkm)),collapse=',')), '108 is not the present-gene count; top108 by mean/variance and expression-filter variants are in bulk csv.', '', 'Bulk lm ifng_score ~ response + mye_bulk + tcell_bulk:', capture.output(print(summary(fit_bulk))), '', 'Full camera/fry tables: sensitivity_camera_tables.csv, sensitivity_fry_tables.csv; designs: sensitivity_designs.txt')
writeLines(lines,'sensitivity_summary.txt')
cat(paste(lines,collapse='\n'),'\n')
