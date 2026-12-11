#!/usr/bin/env Rscript
args <- commandArgs(TRUE)
scripts <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
root <- dirname(scripts)
runtime <- file.path(root,".runtime")
py <- Sys.getenv("CHARLS_MODEL_PYTHON","python3")
invoke <- function(exe,argv){
 status <- system2(exe,vapply(argv,shQuote,character(1)))
 if(status!=0) stop("Execution failed: ",basename(argv[1]))
}
if(!length(args)){
 stopifnot(dir.exists(runtime),dir.exists(file.path(root,"raw_staged")))
 stopifnot(dir.exists(runtime))
 work <- tempfile("coherence-",tmpdir=runtime);stopifnot(dir.create(work,mode="0700"))
 cat("分析暂存目录 ",work,"\n")
 invoke(py,c("-B",file.path(scripts,"04b_prepare.py"),work))
 for(stage in c("chains","models","cca"))
   invoke(file.path(R.home("bin"),"Rscript"),c(file.path(scripts,"04b_logical_coherence_upgrades.R"),stage,work))
 invoke(py,c("-B",file.path(scripts,"04b_pool_and_report.py"),work))
 quit(status=0)
}
stopifnot(length(args) %in% c(2,4))
stage <- args[1]; work <- normalizePath(args[2],mustWork=TRUE)
stopifnot(dirname(work)==runtime, startsWith(basename(work),"coherence-"))
.libPaths(c(file.path(runtime,"Rlib-4.6"),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(survival)})
setDTthreads(1)
for(src in c("03_survival_models.R","04_imputation.R","04_models.R","04_extensions.R","04_scenarios.R")) source(file.path(scripts,src))
d <- fread(file.path(work,"cohort.csv"),data.table=FALSE)
panel <- fread(file.path(work,"panel.csv"),data.table=FALSE)
stopifnot(nrow(d)==11304,!anyDuplicated(d$pid),!anyDuplicated(panel[c("pid","wave")]))
tasks <- expand.grid(year=c(2011,2015),seed=seeds04())
jobs <- function(fun) {
  status <- parallel::mclapply(seq_len(nrow(tasks)),function(i) {
    y <- tasks$year[i]; s <- tasks$seed[i]
    tryCatch({fun(y,s); TRUE},error=function(e){message(y," ",s,": ",conditionMessage(e));FALSE})
  },mc.cores=as.integer(Sys.getenv("CHARLS_WORKERS","6")),mc.preschedule=FALSE)
  stopifnot(all(vapply(status,identical,logical(1),TRUE)))
}
if(stage=="chains"){
 jobs(function(y,s){
   f<-file.path(work,paste0("imp_",y,"_",s,".rds"))
   if(!file.exists(f)) mi_chain(d,y,s,work,iterations=60L,prospective_cvd=TRUE)
   obj<-readRDS(f);stopifnot(obj$iterations==60L,identical(obj$pid,mi_inputs(d,y)$pid))
 })
 mi_quality(d,work)
} else if(stage=="models"){
 source(file.path(scripts,"04b_estimands.R"))
 jobs(function(y,s) upgrade_job(d,y,s,work))
} else if(stage=="one"){
 source(file.path(scripts,"04b_estimands.R"))
 upgrade_job(d,as.integer(args[3]),as.integer(args[4]),work)
} else if(stage=="cca"){
 source(file.path(scripts,"04b_estimands.R"))
 out<-file.path(work,"cca");dir.create(out,showWarnings=FALSE)
 dd<-mi_inputs(d,2011);baseline_models(dd,covars(dd,2011,3,"death"),out)
 dd<-mi_inputs(d,2015);group<-clean_reference(dd)
 fwrite(rbindlist(lapply(c("death","frailty"),function(k)
   rbind(fit04(dd,2015,k,group,"clean")$rows,fit04(dd,2015,k,dd$gi_trajectory,"same_sample_never",which_rows=!is.na(group))$rows))),file.path(out,"landmark.csv"))
} else stop("Unknown stage")

