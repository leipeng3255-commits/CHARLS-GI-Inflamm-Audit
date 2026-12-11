audit_missing<-function(d,work){
  counts<-list();flow<-list();comp<-list()
  for(y in c(2011,2015)){
    base<-if(y==2011)d else d[d$flag_paired_blood==1,]
    dd<-mi_inputs(base,y);cv<-covars(dd,y,3,"death");z<-endpoint(dd,y,"death")
    ok<-valid04(z,primary04("death"));ok[is.na(ok)]<-FALSE
    miss<-is.na(cv);cc<-rowSums(miss)==0;keep<-rep(TRUE,nrow(dd))
    for(k in names(cv)){
      v<-miss[,k];counts[[length(counts)+1]]<-data.frame(year=y,variable=k,denominator=nrow(dd),missing=sum(v),percent=100*mean(v),only_this_missing=sum(v&rowSums(miss)==1),
        additional_in_display_order=sum(v&keep),n_after_order=sum(keep&!v),missing_among_time_valid=sum(v&ok))
      keep<-keep&!v
    }
    flow[[length(flow)+1]]<-data.frame(year=y,start=nrow(base),untyped=nrow(base)-nrow(dd),typed=nrow(dd),incomplete_covariates=sum(!cc),complete_covariates=sum(cc),
       invalid_time_in_complete=sum(cc&!ok),invalid_time_in_incomplete=sum(!cc&!ok),cca=sum(cc&ok),mi_time_valid=sum(ok))
    stopifnot(sum(cc&ok)==if(y==2011)7727 else 4267)
    vars<-list(age=dd[[paste0("age_",y)]],sex=dd[[paste0("sex_",y)]],phenotype=dd[[if(y==2011)"gi_pheno_main_2011" else "gi_trajectory"]],mortality=dd$death_event)
    for(k in names(vars)){
      x<-vars[[k]];aa<-x[cc&!is.na(x)];bb<-x[!cc&!is.na(x)]
      if(k=="age"){
        test<-t.test(aa,bb);comp[[length(comp)+1]]<-data.frame(year=y,variable=k,level="mean",valid_complete=length(aa),valid_missing=length(bb),
           complete=mean(aa),missing=mean(bb),difference=mean(aa)-mean(bb),diff_lower=test$conf.int[1],diff_upper=test$conf.int[2],p=test$p.value)
      }else{
        pv<-suppressWarnings(chisq.test(table(x,cc)))$p.value
        for(v in sort(unique(na.omit(x)))){
          test<-prop.test(c(sum(aa==v),sum(bb==v)),c(length(aa),length(bb)),correct=FALSE)
          comp[[length(comp)+1]]<-data.frame(year=y,variable=k,level=as.character(v),valid_complete=length(aa),valid_missing=length(bb),
            count_complete=sum(aa==v),count_missing=sum(bb==v),complete=mean(aa==v),missing=mean(bb==v),difference=mean(aa==v)-mean(bb==v),
            diff_lower=test$conf.int[1],diff_upper=test$conf.int[2],p=pv)
        }
      }
    }
  }
  tab<-rbindlist(counts);print(as.data.frame(tab),row.names=FALSE)
  fwrite(tab,file.path(work,'missingness.csv'));fwrite(rbindlist(flow),file.path(work,'flow.csv'));fwrite(rbindlist(comp,fill=TRUE),file.path(work,'missing_groups.csv'))
}
scenariojob<-function(k,d,work){
 rows<-list();coefs<-list()
 addfit<-function(...){
   f<-fit04(...);rows[[length(rows)+1]]<<-f$rows;ff<-f$full;ff$outcome<-k;coefs[[length(coefs)+1]]<<-ff
 }
 a<-fread(file.path(work,"access.csv"),data.table=FALSE)
 d<-merge(d,a,by='pid',all.x=TRUE,sort=FALSE);d$insurance<-factor(d$insurance)
 gi<-d$gi_2011;g<-d$gi_pheno_main_2011;ch<-d$gi_med_chinese_2011;we<-d$gi_med_western_2011
 tr<-ifelse(gi==0,"none",ifelse(ch==1&we==1,"both",ifelse(ch==1,"chinese",ifelse(we==1,"western",ifelse(d$gi_no_treatment_2011==1,"none","other")))))
 tx<-factor(tr);co<-covars(d,2011,3,k)
 ax<-ifelse(gi==0,0,ifelse(d$high_crp_2011==0 & d$anemia_2011==0,1,ifelse(d$high_crp_2011==1 & d$anemia_2011==0,2,ifelse(d$high_crp_2011==0 & d$anemia_2011==1,3,ifelse(d$high_crp_2011==1 & d$anemia_2011==1,4,NA)))))
 if(k=="nco"){
   for(x in c('gi_pheno_main_2011','four_2011'))for(mt in c("Weibull","FG_upper"))addfit(d,2011,k,d[[x]],x,mt)
 }else{
   addfit(d,2011,k,g,"main_CCA")
   if(k %in% c("death","frailty","iadl")){
     ex<-d[,c("insurance","outpatient","inpatient")];full<-data.frame(ex,therapy=tx);common<-complete.cases(full)
     addfit(d,2011,k,g,"access_common_reference",which_rows=common)
     addfit(d,2011,k,g,"access_adjusted",extra=ex,which_rows=common)
     addfit(d,2011,k,g,"access_plus_treatment",extra=full,which_rows=common)
   }
   if(k %in% c('death','frailty','iadl','cvd'))addfit(d,2011,k,ax,"components")
   addfit(d,2011,k,d$gi_pheno_strict_2011,"strict")
   active<-ifelse(gi==0,0,ifelse((ch==1|we==1),g,NA))
   addfit(d,2011,k,active,"treated_GI_only")
   addfit(d,2011,k,g,"no_high_CRP",which_rows=!d$flag_crp_gt10_2011 %in% 1)
   addfit(d,2011,k,g,"cancer_confirmed_negative",which_rows=d$flag_cancer_2011==0)
   addfit(d,2011,k,g,"W2_lag",lag=TRUE)
   addfit(d,2011,k,g,"weight_common_unweighted",which_rows=is.finite(d$blood_weight_2011)&d$blood_weight_2011>0&!is.na(d$communityID))
   addfit(d,2011,k,g,"blood_weight_PSU",w=d$blood_weight_2011)
   paired<-d[d$flag_paired_blood==1,]
   addfit(paired,2015,k,paired$gi_trajectory,"trajectory_no_high_CRP",which_rows=!paired$flag_crp_gt10_2011 %in% 1 & !paired$flag_crp_gt10_2015 %in% 1)
   addfit(paired,2015,k,paired$gi_trajectory,"trajectory_confirmed_negative",which_rows=paired$flag_cancer_2011==0)
 }
 fwrite(rbindlist(rows,fill=TRUE),file.path(work,paste0("scenario_",k,".csv")))
 fwrite(rbindlist(coefs,fill=TRUE),file.path(work,paste0("coef04_",k,".csv")))
 TRUE
}
subjob<-function(k,d,work){
  g<-d$gi_pheno_main_2011;ss<-list(age60=as.integer(d$age_2011>=60),female=d$sex_2011-1,rural=d$rural_2011,ever_smoker=as.integer(d$smoking_status_2011!=0),
       bmi24=as.integer(d$bmi_screened_2011>=24),arthritis=d$arthritis_2011)
  rows<-list()
  for(key in names(ss)){
    zz<-ss[[key]];joint<-fit04(d,2011,k,g,key,int=zz)
    for(j in 0:1){
      f<-fit04(d,2011,k,g,key,which_rows=zz==j)
      r<-f$rows;r$level<-j;r$interaction_p<-joint$rows$interaction_p[1];rows[[length(rows)+1]]<-r
    }
  }
  fwrite(rbindlist(rows),file.path(work,paste0("forest_",k,".csv")));TRUE
}
fijob<-function(d,work,cv=covars(d,2011,3,"frailty"),outdir=work){
 ev<-fread(file.path(work,"fi_events.csv"),data.table=FALSE);dd<-merge(d,ev,by="pid",sort=FALSE)
 l<-fread(file.path(work,"fi_long.csv"),data.table=FALSE)
 v<-data.frame(pid=d$pid,grp=factor(d$gi_pheno_main_2011),cv)
 l<-merge(l,v,by="pid");rows<-list();slopes<-list()
 for(k in c("full","no_cesd","no_function","neither")){
   rows[[k]]<-fit04(dd,2011,k,dd$gi_pheno_main_2011,k,co=cv[match(dd$pid,d$pid),,drop=FALSE])$rows
   df<-na.omit(l[l$variant==k & l$time>=0,]);df$pid<-factor(df$pid)
   f<-nlme::lme(reformulate(c("grp*time",names(cv)),"FI"),random=~1|pid,data=df,method="REML",
     control=nlme::lmeControl(opt="optim",msMaxIter=300))
   # Inverse compound-symmetric covariance and empirical person-cluster sandwich for fixed slopes.
   X<-model.matrix(reformulate(c("grp*time",names(cv))),df)
   ids<-as.character(df$pid);gr<-match(ids,unique(ids))
   tau<-as.numeric(nlme::VarCorr(f)[1,"Variance"]);sig<-f$sigma^2
   ns<-tabulate(gr);sx<-rowsum(X,gr,reorder=FALSE);scale_i<-tau/(sig+ns*tau)
   ViX<-(X-sx[gr,,drop=FALSE]*scale_i[gr])/sig
   resid<-df$FI-drop(X%*%nlme::fixef(f));sc<-rowsum(ViX*resid,gr,reorder=FALSE)
   bread<-solve(crossprod(X,ViX));Vfix<-bread%*%crossprod(sc)%*%bread*length(ns)/(length(ns)-1)
   beta<-nlme::fixef(f);se<-sqrt(diag(Vfix));tt<-data.frame(term=names(beta))
   rr<-data.frame(variant=k,term=tt$term,estimate=beta,se=se,lower=beta-1.959964*se,upper=beta+1.959964*se,
      p=2*pnorm(-abs(beta/se)),n=length(ns),observations=nrow(df),loglik=as.numeric(logLik(f)))
   for(j in 0:2){
     g<-setNames(rep(0,nrow(tt)),tt$term);g['time']<-1
     if(j>0)g[paste0('grp',j,':time')]<-1
     est<-sum(g*nlme::fixef(f));se<-sqrt(drop(g%*%Vfix%*%g))
     rr<-rbind(rr,data.frame(variant=k,term=paste0('annual_slope_G',j),estimate=est,se=se,lower=est-1.96*se,upper=est+1.96*se,p=2*pnorm(-abs(est/se)),n=length(unique(df$pid)),observations=nrow(df),loglik=as.numeric(logLik(f))))
   }
   slopes[[k]]<-rr
 }
 fwrite(rbindlist(rows),file.path(outdir,'fi_incident.csv'));fwrite(rbindlist(slopes),file.path(outdir,'fi_slopes.csv'));TRUE
}

