#!/usr/bin/env Rscript
args=commandArgs(trailingOnly=TRUE)
if(length(args)!=3) stop("add_q.R input output_all output_q05")
suppressPackageStartupMessages(library(qvalue))
d=read.delim(args[1],check.names=FALSE)
ok=is.finite(d$P_emp)
d$Q_BH=NA_real_; d$Q_storey=NA_real_
d$Q_BH[ok]=p.adjust(d$P_emp[ok],method="BH")
qq=qvalue(d$P_emp[ok])
d$Q_storey[ok]=qq$qvalues
d$significant_q05=!is.na(d$Q_storey) & d$Q_storey<0.05
d=d[order(d$Q_storey,d$P_emp,-d$PBS_obs,na.last=TRUE),]
write.table(d,args[2],sep="\t",quote=FALSE,row.names=FALSE,na="NA")
write.table(d[d$significant_q05,],args[3],sep="\t",quote=FALSE,row.names=FALSE,na="NA")
cat("pi0",qq$pi0,"\n")
cat("q<0.05",sum(d$significant_q05,na.rm=TRUE),"\n")
