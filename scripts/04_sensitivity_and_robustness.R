#!/usr/bin/env Rscript
# 运行 Rscript scripts/04_sensitivity_and_robustness.R。--resume 路径仅适用于本次分析专属的 APFS 暂存区。
args<-commandArgs(FALSE)
scripts<-dirname(normalizePath(sub("^--file=","",grep("^--file=",args,value=TRUE)[1])))
root<-dirname(scripts)
runtime<-file.path(root,".runtime")
py<-Sys.getenv("CHARLS_MODEL_PYTHON","python3")
rawpy<-Sys.getenv("CHARLS_RAW_PYTHON",py)
runpython<-function(exe,args){
  status<-system2(exe,c("-B",vapply(args,shQuote,character(1))))
  if(status!=0)stop("Python failed: ",args[1])
}
 stopifnot(dir.exists(runtime),dir.exists(file.path(root,"raw_staged")))
stopifnot(dir.exists(runtime),dir.exists(file.path(root,"raw_staged")))
argv<-commandArgs(TRUE);resume<-length(argv)==2 && argv[1]=="--resume"
if(length(argv)>0 && !resume)stop("Usage: 04_sensitivity_and_robustness.R [--resume existing_work_directory]")
if(resume){
 work<-normalizePath(argv[2],mustWork=TRUE)
 stopifnot(dirname(work)==normalizePath(runtime),startsWith(basename(work),"sensitivity-"))
}else{
 work<-tempfile("sensitivity-",tmpdir=runtime)
 stopifnot(dir.create(work,mode="0700"))
}
cat("本次工作目录 ",work,"\n")
.libPaths(c(file.path(runtime,paste0("Rlib-",R.version$major,".",strsplit(R.version$minor,".",fixed=TRUE)[[1]][1])),.libPaths()))
pkgs<-c("survival","data.table","nlme","survey","mice","brglm2")
stopifnot(all(vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)))
suppressPackageStartupMessages({library(survival);library(data.table)})
setDTthreads(1);set.seed(2026);options(survey.lonely.psu="adjust")
for(src in c("03_survival_models.R","03_wave6.R","04_imputation.R","04_models.R","04_scenarios.R","04_extensions.R","04_w6.R"))source(file.path(scripts,src))
checkparallel<-function(jobs,fun,cores=4){
  ans<-parallel::mclapply(jobs,function(j)tryCatch(fun(j),error=function(e)paste(j,conditionMessage(e))),mc.cores=cores,mc.preschedule=FALSE)
  bad<-!vapply(ans,identical,logical(1),TRUE)
  if(any(bad))stop(paste(unlist(ans[bad]),collapse=" | "))
}
exists04<-function(names)all(file.exists(file.path(work,names))) && all(file.size(file.path(work,names))>0)
if(!resume || !exists04(c("cohort.csv","panel.csv","visits.csv")))runpython(py,c(file.path(scripts,"03_model_io.py"),work))
if(!resume || !exists04(c("fi_events.csv","fi_long.csv","fi_rebuild.csv","w6_diag.csv","access.csv")))runpython(rawpy,c(file.path(scripts,"04_raw_checks.py"),work))
d<-fread(file.path(work,"cohort.csv"),data.table=FALSE);panel<-fread(file.path(work,"panel.csv"),data.table=FALSE)
stopifnot(nrow(d)==11304,sum(d$flag_paired_blood)==7352,!anyDuplicated(d$pid),!anyDuplicated(panel[c("pid","wave")]))
audit_missing(d,work)
tasks<-expand.grid(year=c(2011,2015),seed=seeds04())
checkparallel(seq_len(nrow(tasks)),function(i){
  y<-tasks$year[i];seed<-tasks$seed[i]
  rds<-file.path(work,paste0("imp_",y,"_",seed,".rds"));fit<-paste0("fit_",y,"_",seed,".csv")
  prior<-if(resume && file.exists(rds))tryCatch(readRDS(rds),error=function(e)NULL) else NULL
  ok<-!is.null(prior) && identical(prior$pid,mi_inputs(d,y)$pid) && identical(prior$iterations,30L) && identical(unname(prior$methods["lung"]),"ridgelogit")
  if(!ok)mi_chain(d,y,seed,work)
  outdated<-function(name)!exists04(name) || file.mtime(file.path(work,name))<file.mtime(rds)
  if(!ok || outdated(fit) || (y==2011 && outdated(paste0("shift_",seed,".csv"))))mifits(d,y,seed,work)
  if(y==2011 && (!ok || outdated(paste0("extra_",seed,".csv"))))mi_extra_bias(d,seed,work)
  TRUE
})
mi_quality(d,work)
checkparallel(seeds04(),function(seed){
  files<-file.path(work,paste0(c("binaryfit_","binaryshift_"),seed,".csv"))
  imp<-file.path(work,paste0("imp_2011_",seed,".rds"))
  if(!resume || !all(file.exists(files)) || any(file.mtime(files)<file.mtime(imp)))binary_revision(d,seed,work)
  sparse<-file.path(work,paste0("sparsecheck_",seed,".csv"))
  if(!resume || !file.exists(sparse) || file.mtime(sparse)<file.mtime(imp))sparse_stress(d,seed,work)
  TRUE
})
outcomes<-c("death","frailty","depression","adl","iadl","cvd","nco")
checkparallel(outcomes,function(k){
 if(!resume || !exists04(paste0(c("scenario_","coef04_"),k,".csv")))scenariojob(k,d,work)
 TRUE
})
checkparallel(c("death","frailty","iadl","cvd"),function(k){
 if(!resume || !exists04(paste0("forest_",k,".csv")))subjob(k,d,work)
 TRUE
})
if(!resume || !exists04(c("fi_incident.csv","fi_slopes.csv")))fijob(d,work)
if(!resume || !exists04("component_contrasts.csv"))component_tests(d,work)
if(!resume || !exists04(paste0("wave_",c("au","coeff","cross","lab","pure","summ"),".csv")))wave04(d,work)
runpython(py,c(file.path(scripts,"04_assemble.py"),work))
cat(readLines(file.path(root,"results","04_robustness_report.md"),encoding="UTF-8"),sep="\n")

