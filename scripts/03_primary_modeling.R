#!/usr/bin/env Rscript
# 入口：Rscript scripts/03_primary_modeling.R
args0<-commandArgs(trailingOnly=FALSE)
scripts<-dirname(normalizePath(sub("^--file=","",grep("^--file=",args0,value=TRUE)[1])))
root<-dirname(scripts);stopifnot(dir.exists(file.path(root,"raw_staged")),dir.exists(file.path(root,"data_derived")))
runtime<-file.path(root,".runtime")
rlib<-file.path(runtime,paste0("Rlib-",R.version$major,".",strsplit(R.version$minor,".",fixed=TRUE)[[1]][1]))
.libPaths(c(rlib,.libPaths()))
required<-c("survival","survey","brglm2","nnet","data.table")
missing<-required[!sapply(required,requireNamespace,quietly=TRUE)]
if(length(missing)){
  stopifnot(dir.exists(runtime));dir.create(rlib,showWarnings=FALSE)
  install.packages(missing,lib=rlib,repos="https://cloud.r-project.org");.libPaths(c(rlib,.libPaths()))
}
stopifnot(all(sapply(required,requireNamespace,quietly=TRUE)))
suppressPackageStartupMessages({library(survival);library(data.table)})
setDTthreads(1);options(survey.lonely.psu="adjust")
source(file.path(scripts,"03_survival_models.R"));source(file.path(scripts,"03_tables_secondary.R"));source(file.path(scripts,"03_wave6.R"))
main<-function(){
  results<-file.path(root,"results");work<-tempfile(".primary-",tmpdir=results)
  stopifnot(dir.create(work));on.exit(unlink(work,recursive=TRUE),add=TRUE)
  py<-Sys.getenv("CHARLS_MODEL_PYTHON",unset="python3")
  python<-function(script){rc<-system2(py,c(shQuote(file.path(scripts,script)),shQuote(work)));if(rc!=0)stop(script," failed");TRUE}
  python("03_model_io.py");d<-fread(file.path(work,"cohort.csv"),data.table=FALSE);panel<-fread(file.path(work,"panel.csv"),data.table=FALSE)
  stopifnot(nrow(d)==11304,sum(d$flag_paired_blood)==7352,!anyDuplicated(d$pid),!anyDuplicated(panel[,c("pid","wave")]))
  pkgs<-unique(c("arrow","survival","icenReg","cmprsk","rms","WeightIt","cobalt","survey","broom","writexl","interactionR",required))
  env<-data.frame(runtime="R",package=pkgs,version=sapply(pkgs,function(p)if(requireNamespace(p,quietly=TRUE))as.character(packageVersion(p)) else "missing"))
  fwrite(rbind(env,fread(file.path(work,"python_environment.csv"))),file.path(work,"environment.csv"))
  outcomes<-c("death","frailty","depression","adl","iadl","cvd")
  jobs<-c(paste0("core:",outcomes),paste0("spline:",outcomes),"table1","iptw","w6","bias")
  job<-function(nm){
    tryCatch({
      if(startsWith(nm,"core:"))corejob(sub("core:","",nm),d,panel,work)
      else if(startsWith(nm,"spline:"))splinejob(sub("spline:","",nm),d,work)
      else switch(nm,table1=tableone(d,work),iptw=iptw(d,panel,work),w6=wavejob(d,work),bias=raw_bias(d,panel,work))
      TRUE
    },error=function(e)paste(nm,conditionMessage(e)))
  }
  done<-parallel::mclapply(jobs,job,mc.cores=4,mc.preschedule=FALSE)
  if(!all(vapply(done,identical,logical(1),TRUE)))stop(paste(unlist(done),collapse=" | "))
  python("03_mediation.py");python("03_risk_interaction.py");python("03_export_report.py")
  report<-file.path(results,"03_statistical_report.md");cat(readLines(report,encoding="UTF-8"),sep="\n")
}
main()

