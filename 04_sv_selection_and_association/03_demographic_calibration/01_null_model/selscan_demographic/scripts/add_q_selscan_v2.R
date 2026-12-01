#!/usr/bin/env Rscript
args=commandArgs(trailingOnly=TRUE)
if(length(args)!=4) stop("add_q_selscan_v2.R site_p window_p output_all output_q05_primary")
suppressPackageStartupMessages(library(qvalue))
site=read.delim(args[1],check.names=FALSE)
win=read.delim(args[2],check.names=FALSE)
qfun=function(p){
  p=as.numeric(p); ok=is.finite(p); bh=rep(NA_real_,length(p)); st=rep(NA_real_,length(p))
  if(sum(ok)>0){
    bh[ok]=p.adjust(p[ok],method="BH")
    if(sum(ok)>=4){
      zz=try(qvalue(p[ok])$qvalues,silent=TRUE)
      if(inherits(zz,"try-error")) st[ok]=bh[ok] else st[ok]=zz
    } else st[ok]=bh[ok]
  }
  list(bh=bh,st=st)
}
qs=qfun(site$P_site_emp)
qf=qfun(win$P_window_frac_emp)
qm=qfun(win$P_window_mean_emp)
site$Q_site_BH=qs$bh; site$Q_site_storey=qs$st
win$Q_window_frac_BH=qf$bh; win$Q_window_frac_storey=qf$st
win$Q_window_mean_BH=qm$bh; win$Q_window_mean_storey=qm$st
keyw=paste(win$CHROM,win$window_start,win$window_end,sep=":")
keys=paste(site$CHROM,site$window_start,site$window_end,sep=":")
idx=match(keys,keyw)
site$Q_window_frac_BH=win$Q_window_frac_BH[idx]
site$Q_window_frac_storey=win$Q_window_frac_storey[idx]
site$Q_window_mean_BH=win$Q_window_mean_BH[idx]
site$Q_window_mean_storey=win$Q_window_mean_storey[idx]
site$pass_site_q05=is.finite(site$Q_site_storey) & site$Q_site_storey<0.05
site$pass_window_frac_q05=is.finite(site$Q_window_frac_storey) & site$Q_window_frac_storey<0.05
site$pass_window_mean_q05=is.finite(site$Q_window_mean_storey) & site$Q_window_mean_storey<0.05
site$pass_both_frac_q05=site$pass_site_q05 & site$pass_window_frac_q05
site$pass_both_mean_q05=site$pass_site_q05 & site$pass_window_mean_q05
site=site[order(site$Q_site_storey,site$P_site_emp,na.last=TRUE),]
write.table(site,args[3],sep="\t",quote=FALSE,row.names=FALSE,na="NA")
write.table(site[site$pass_both_frac_q05,],args[4],sep="\t",quote=FALSE,row.names=FALSE,na="NA")
write.table(win,paste0(args[3],".windows.tsv"),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
cat("site q<0.05",sum(site$pass_site_q05,na.rm=TRUE),
    "primary frac-window q<0.05",sum(win$Q_window_frac_storey<0.05,na.rm=TRUE),
    "SV both primary",sum(site$pass_both_frac_q05,na.rm=TRUE),
    "SV both mean sensitivity",sum(site$pass_both_mean_q05,na.rm=TRUE),"\n")
