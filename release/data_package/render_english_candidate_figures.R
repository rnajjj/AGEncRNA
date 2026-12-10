# Re-render website figures in English without changing analysis results.
Sys.setenv(LC_ALL="C", LANG="C")
Sys.setlocale("LC_CTYPE", ".UTF-8")
.libPaths(c(normalizePath("local_env/R-library"), .libPaths()))
suppressPackageStartupMessages({library(edgeR); library(ggplot2); library(ragg); library(jsonlite)})
out <- "data/website_exports/2026-09-25_english_figures_v1"
if(dir.exists(out) && length(list.files(out,all.files=FALSE))>0) stop("Output already exists; refusing overwrite")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
log_event <- function(text) {
  line <- paste0("[",Sys.time(),"] english-figures: ",text)
  cat(line,"\n");flush.console();cat(line,"\n",file="change.log",append=TRUE)
}
source_dir <- "rerun/09_aging_ncRNA/results/final_ncRNA_candidate_summary"
candidates <- read.csv("data/website_exports/2026-09-23_v1/tables/aging_ncrna_candidates.csv",check.names=FALSE)
source_candidates <- read.csv(file.path(source_dir,"FDR0.05_ncRNA\u57fa\u56e0\u6e05\u5355.csv"),check.names=FALSE,fileEncoding="UTF-8-BOM")
correlations <- read.csv(file.path(source_dir,"FDR0.05_ncRNA\u5b8c\u6574\u76f8\u5173\u7cfb\u6570\u5206\u5e03.csv"),check.names=FALSE,fileEncoding="UTF-8")
raw <- readRDS("rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds")
stopifnot(nrow(candidates)==19)
theme_set(theme_bw(base_size=13,base_family="Arial"))
text_inventory <- list(); age_data <- list(); histogram_data <- list(); saved <- character()
save_figure <- function(plot,path,key) {
  labels <- unlist(lapply(plot$labels,as.character),use.names=FALSE)
  has_han <- function(label) { codes <- utf8ToInt(enc2utf8(label)); any(codes>=0x3400 & codes<=0x9FFF) }
  stopifnot(!any(vapply(labels,has_han,logical(1))))
  text_inventory[[key]] <<- labels
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  ggsave(path,plot,width=8,height=6,dpi=180,device=ragg::agg_png)
  saved <<- c(saved,path)
}
for(u in unique(candidates$analysis_unit)) {
  pb <- raw$pseudobulk[[u]]; dm <- raw$donor_meta[[u]]
  keep <- dm$gender %in% c("F","M") & dm$n_cells>=20
  dm2 <- dm[keep,]
  dm2$Sex <- factor(dm2$gender,levels=c("F","M"))
  dm2$age_c <- dm2$age-mean(dm2$age)
  dm2$exp_names <- factor(dm2$exp_names)
  y <- DGEList(counts=pb[,dm2$personid,drop=FALSE])
  design_full <- model.matrix(~age_c+Sex+exp_names,data=dm2)
  y <- y[filterByExpr(y,design=design_full),,keep.lib.sizes=FALSE]
  y <- calcNormFactors(y,method="TMM")
  logcpm <- cpm(y,log=TRUE)
  batch_mean_age <- sort(tapply(dm2$age,dm2$exp_names,mean))
  batch <- factor(dm2$exp_names,levels=names(batch_mean_age))
  for(i in which(candidates$analysis_unit==u)) {
    row <- candidates[i,]; g <- row$gene; key <- row$candidate_key
    original <- source_candidates[source_candidates[["\u7ec6\u80de\u7c7b\u578b"]]==u & source_candidates[["ncRNA\u57fa\u56e0"]]==g,]
    stopifnot(nrow(original)==1,g %in% rownames(logcpm),
              isTRUE(all.equal(row$fdr_ncrna_subset,original[["FDR"]][1],tolerance=1e-13)))
    points <- data.frame(personid=dm2$personid,age=dm2$age,expr=as.numeric(logcpm[g,]),batch=as.integer(batch))
    age_data[[key]] <- data.frame(candidate_key=key,points)
    direction <- if(row$direction=="up") "Increases with age" else "Decreases with age"
    p <- ggplot(points,aes(age,expr))+
      geom_point(aes(color=batch),size=2.5,alpha=.85)+
      geom_smooth(aes(linetype="Linear fit"),method="lm",se=FALSE,color="black",linewidth=.6,formula=y~x)+
      geom_smooth(aes(linetype="LOESS"),method="loess",se=TRUE,span=1,color="steelblue",fill="steelblue",alpha=.15,linewidth=.7,formula=y~x)+
      scale_linetype_manual(name=NULL,values=c("Linear fit"="dashed","LOESS"="solid"))+
      scale_color_viridis_c(name="Batch rank\n(by mean age)")+
      labs(title=paste0(g," (",u,")"),
           subtitle=paste0("FDR = ",signif(row$fdr_ncrna_subset,3)," | ",direction,"\nPoints colored by batch; dashed: linear fit; solid and shading: LOESS"),
           caption="Fits are not batch-adjusted. Curvature may reflect batch structure\nrather than established nonlinear biological effects.",x="Age (years)",y="logCPM")+
      theme(plot.subtitle=element_text(size=10,color="grey30"),plot.caption=element_text(size=9,hjust=0),legend.position="right")
    save_figure(p,file.path(out,basename(row$age_trend_image)),paste0(key,"_age"))
    r <- correlations$spearman_r[correlations$analysis_unit==u & correlations$ncRNA_gene==g]
    stopifnot(length(r)>0,all(is.finite(r)),all(abs(r)<=1))
    cutoff <- original[["Top200\u76f8\u5173\u7cfb\u6570\u622a\u65ad\u503c(\u89c2\u6d4b)"]][1]
    null_cutoff <- original[["\u7f6e\u6362\u68c0\u9a8c\u96f6\u5206\u5e03\u4e2d\u4f4d\u6570\u622a\u65ad\u503c"]][1]
    hist_df <- data.frame(r=r)
    p <- ggplot(hist_df,aes(r))+
      geom_histogram(bins=60,fill="grey70",color="grey40",linewidth=.2)+
      geom_vline(xintercept=c(cutoff,-cutoff),color="black",linetype="dashed",linewidth=.6)+
      geom_vline(xintercept=c(null_cutoff,-null_cutoff),color="firebrick",linetype="dashed",linewidth=.6)+
      labs(title=paste0(g," (",u,")"),
           subtitle=paste0("Correlations with ",format(length(r),big.mark=",")," background mRNAs | FDR = ",signif(row$fdr_ncrna_subset,3),
             "\nDashed black: top-200 cutoff (+/-",round(cutoff,3),")",
             "\nDashed red: median permutation-null cutoff (+/-",round(null_cutoff,3),")"),
           x="Spearman correlation (r)",y="Number of genes")+
      theme(plot.subtitle=element_text(size=10,color="grey30"))
    histogram_data[[key]] <- data.frame(candidate_key=key,n_values=length(r),sum_r=sum(r),
                                       cutoff=cutoff,null_cutoff=null_cutoff)
    save_figure(p,file.path(out,basename(row$correlation_histogram_image)),paste0(key,"_histogram"))
    log_event(paste("Rendered English figures:",u,g))
  }
}
stopifnot(length(saved)==38)
write.csv(do.call(rbind,age_data),file.path(out,"age_plot_points.csv"),row.names=FALSE)
write.csv(do.call(rbind,histogram_data),file.path(out,"histogram_inputs.csv"),row.names=FALSE)
write_json(text_inventory,file.path(out,"plot_text.json"),pretty=TRUE,auto_unbox=TRUE)
capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
writeLines("38 English-only candidate figures rendered from unchanged analysis inputs",file.path(out,"COMPLETE"))
log_event("COMPLETE: 38 English-only PNGs; original analysis and figures unchanged.")
