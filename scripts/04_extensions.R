component_tests<-function(d,work){
 rows<-list();gi<-d$gi_2011;axis<-d$high_crp_2011;an<-d$anemia_2011
 group<-ifelse(gi==0,0,1+axis+2*an)
 for(k in c("death","frailty","iadl","cvd")){
  f<-fit04(d,2011,k,group,'components')
  choices<-list(CRP_vs_noninfl=c(-1,1,0,0),anemia_vs_noninfl=c(-1,0,1,0),both_vs_noninfl=c(-1,0,0,1),CRP_vs_anemia=c(0,1,-1,0),both_vs_CRP=c(0,-1,0,1),both_vs_anemia=c(0,0,-1,1),interaction=c(1,-1,-1,1))
  for(nm in names(choices)){g<-choices[[nm]];b<-setNames(sum(g*f$beta),nm);V<-matrix(drop(g%*%f$V%*%g));r<-coef_table(k,b,V);r$n<-f$rows$n[1];r$events<-f$rows$events[1];rows[[length(rows)+1]]<-r}
 }
 fwrite(rbindlist(rows),file.path(work,'component_contrasts.csv'));TRUE
}
mi_extra_bias<-function(d,seed,work){
 dd<-mi_inputs(d,2011);imp<-readRDS(file.path(work,paste0("imp_2011_",seed,".rds")))
 raw<-dd$gi_2011;harm<-dd$r1digeste;ax<-dd$axis_2011;ph<-function(g)ifelse(g==0,0,1+ax)
 scenarios<-list(raw=ph(raw),up=ph(ifelse(raw==0&harm==1,1,raw)),down=ph(ifelse(raw==1&harm==0,0,raw)),harm=ph(harm))
 ok<-complete.cases(as.data.frame(scenarios));rows<-list()
 for(k in c("death","frailty","depression","adl","iadl","cvd"))for(nm in names(scenarios)){
  method<-if(k=="death")"Weibull" else "FG_upper"
  rows[[length(rows)+1]]<-fit04(dd,2011,k,scenarios[[nm]],paste0("revision_",nm),method,co=imp$co,which_rows=ok)$rows
 }
 fwrite(rbindlist(rows),file.path(work,paste0("extra_",seed,".csv")));TRUE
}
mi_quality<-function(d,work){
 tr<-list();logs<-list();audit<-list()
 for(y in c(2011,2015)){
   dd<-mi_inputs(d,y);v<-covars(dd,y,3,'death')
   for(seed in seeds04()){
    obj<-readRDS(file.path(work,paste0('imp_',y,'_',seed,'.rds')));tr[[length(tr)+1]]<-obj$trace
    if(!is.null(obj$logged))logs[[length(logs)+1]]<-obj$logged
    for(k in names(v)){
       s<-v[[k]];m<-is.na(s);z<-obj$co[[k]];stopifnot(all(s[!m]==z[!m]),!anyNA(z))
       if(any(m))audit[[length(audit)+1]]<-data.frame(year=y,variable=k,seed=seed,method=obj$methods[k],n_imputed=sum(m),mean_observed=mean(as.numeric(s[!m])),mean_imputed=mean(as.numeric(z[m])))
    }
   }
 }
 fwrite(rbindlist(tr),file.path(work,'mi_trace.csv'));fwrite(rbindlist(audit),file.path(work,'mi_distribution.csv'))
 if(length(logs))fwrite(rbindlist(logs,fill=TRUE),file.path(work,'mi_logged.csv'));TRUE
}


# Binary GI reports use an identical risk set across all four counterfactual recodings.
binary_revision<-function(d,seed,work){
 dd<-mi_inputs(d,2011);imp<-readRDS(file.path(work,paste0("imp_2011_",seed,".rds")))
 raw<-dd$gi_2011;harm<-dd$r1digeste;common<-!is.na(raw)&!is.na(harm)
 groups<-list(raw=raw,up=ifelse(raw==0&harm==1,1,raw),down=ifelse(raw==1&harm==0,0,raw),harm=harm)
 rr<-list();sh<-list()
 for(k in c("death","frailty","depression","adl","iadl","cvd")){
   fs<-lapply(names(groups),function(n)fit04(dd,2011,k,groups[[n]],n,co=imp$co,which_rows=common,infl=TRUE))
   stopifnot(all(vapply(fs,function(f)identical(f$pid,fs[[1]]$pid),logical(1))))
   for(f in fs)rr[[length(rr)+1]]<-f$rows
   for(n in c("total","up_shapley","down_shapley")){
    w<-switch(n,total=c(-1,0,0,1),up_shapley=c(-.5,.5,-.5,.5),down_shapley=c(-.5,-.5,.5,.5))
    b<-sum(w*vapply(fs,function(f)unname(f$beta),numeric(1)))
    inf<-Reduce(`+`,Map(function(f,a)f$influence*a,fs,w))
    sh[[length(sh)+1]]<-data.frame(model=n,term="grp1",year=2011,outcome=k,method=primary04(k),n=fs[[1]]$rows$n[1],events=fs[[1]]$rows$events[1],beta=b,se=sqrt(sum(inf^2)))
   }
 }
 fwrite(rbindlist(rr),file.path(work,paste0("binaryfit_",seed,".csv")))
 fwrite(rbindlist(sh),file.path(work,paste0("binaryshift_",seed,".csv")));TRUE
}


sparse_stress<-function(d,seed,work){
 dd<-mi_inputs(d,2011);cv<-readRDS(file.path(work,paste0("imp_2011_",seed,".rds")))$co
 obs<-covars(dd,2011,3,"death");rr<-list()
 for(j in 0:1){
  modified<-cv
  for(nm in c("heart","stroke"))modified[[nm]][is.na(obs[[nm]])]<-j
  for(k in c("death","frailty","iadl")){
   rr[[length(rr)+1]]<-fit04(dd,2011,k,dd$gi_pheno_main_2011,paste0("unknown_heart_stroke_set_",j),co=modified)$rows
  }
 }
 fwrite(rbindlist(rr),file.path(work,paste0("sparsecheck_",seed,".csv")));TRUE
}

