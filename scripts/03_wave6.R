firth_fit<-function(dat){
  X<-model.matrix(Y~.,dat);start<-c(qlogis(mean(dat$Y)),rep(0,ncol(X)-1))
  f<-glm(Y~.,data=dat,family=binomial(),method=brglm2::brglmFit,start=start,
    control=brglm2::brglmControl(type="AS_mean",maxit=400,slowit=.5))
  stopifnot(f$converged,all(is.finite(coef(f))));f
}
wavejob<-function(d,work){
 e<-collector();counts<-list();sym<-list();validation<-list()
 symptoms<-c("constipation","diarrhea","indigestion","gastritis","antibiotic","malnutrition")
 for(y in c(2011,2015)){
   dd<-if(y==2011)d else d[d$flag_paired_blood==1,]
   x<-list(log_crp=dd[[paste0("log_crp_",y)]],Hb_1g=dd[[paste0("hb_",y)]],MCV_10fL=dd[[paste0("mcv_",y)]]/10,
      PLT_50=dd[[paste0("plt_",y)]]/50,PHR_5=dd[[paste0("phr_",y)]]/5,phenotype=factor(dd[[paste0("gi_pheno_main_",y)]]),
      repeated_GI=dd$multi_gi,child_food=dd$child_food_shortage,famine=dd$family_starvation,
      child_health_poor=as.numeric(dd$child_health_hs002>=4),private_toilet=dd$private_toilet_before15,
      any_water_flush=as.numeric(dd$child_sanitation_score>0),tap=dd$clean_tap_before15,flush=dd$flush_toilet_before15)
   if(y==2015){x$trajectory<-factor(dd$gi_trajectory);x$baseline_phenotype<-factor(dd$gi_pheno_main_2011)}
   co<-covars(dd,y,2,"death");co<-co[,c("age10","female","rural","education","smoke")]
   for(out in c("w6_uc","w6_cd","w6_any_ibd","w6_ibd_with_gi_diag")){
     counts[[length(counts)+1]]<-data.frame(year=y,outcome=out,eligible=nrow(dd),observed=sum(!is.na(dd[[out]])),cases=sum(dd[[out]],na.rm=TRUE))
     for(k in names(x)){
       dat<-na.omit(data.frame(Y=dd[[out]],exposure=x[[k]],co))
       f<-firth_fit(dat)
       id<-paste("W6",y,out,k,sep="/")
       add(e,"coef",coef_table(id,coef(f),vcov(f),"OR"))
       add(e,"diag",data.frame(model=id,n=nrow(dat),events=sum(dat$Y),convergence=as.integer(!f$converged),iterations=f$iter,
          method="Firth_mean_bias_reduced",loglik=as.numeric(logLik(f)),condition_number=kappa(vcov(f))))
     }
     for(variant in c("joint_blood","joint_history")){
       vars<-if(variant=="joint_blood")c("log_crp","Hb_1g","MCV_10fL","PLT_50") else c(if(y==2015)"trajectory" else "phenotype","repeated_GI","child_food","child_health_poor","any_water_flush")
       dat<-na.omit(data.frame(Y=dd[[out]],as.data.frame(x[vars]),co));f<-firth_fit(dat)
       id<-paste("W6",y,out,variant,sep="/");add(e,"coef",coef_table(id,coef(f),vcov(f),"OR"))
       add(e,"diag",data.frame(model=id,n=nrow(dat),events=sum(dat$Y),convergence=as.integer(!f$converged),iterations=f$iter,method="joint Firth",loglik=as.numeric(logLik(f)),condition_number=kappa(vcov(f))))
       set.seed(3103+y);fold<-integer(nrow(dat));for(j in 0:1){ii<-which(dat$Y==j);fold[ii]<-sample(rep(1:5,length.out=length(ii)))}
       pred<-numeric(nrow(dat));for(j in 1:5){test<-fold==j;fit<-firth_fit(dat[!test,]);pred[test]<-predict(fit,newdata=dat[test,],type="response")}
       n1<-sum(dat$Y);n0<-nrow(dat)-n1;auc<-(sum(rank(pred)[dat$Y==1])-n1*(n1+1)/2)/(n1*n0)
       validation[[length(validation)+1]]<-data.frame(model=id,n=nrow(dat),cases=n1,cv_folds=5,AUC_oof=auc,Brier_oof=mean((dat$Y-pred)^2),observed=mean(dat$Y),predicted=mean(pred))
     }
   }
 }
 fwrite(rbindlist(validation),file.path(work,"w6_prediction.csv"))
 v<-fread(file.path(work,"visits.csv"),data.table=FALSE);v<-merge(v,d[,c("pid","age_2011","sex_2011","rural_2011")],by="pid")
 v$age10<-(v$age_2011+v$year-2011-65)/10;v$female<-v$sex_2011-1;v$proxymark<-as.integer(v$proxy %in% 1)
 v$ever_ibd<-ave(v$any_ibd,v$pid,FUN=function(x)as.numeric(any(x==1,na.rm=TRUE)))
 for(case in c("uc","cd","any_ibd")){
   for(status in 0:1){
    ix<-if(status==0)which(v$any_ibd==0 & v$ever_ibd==0) else which(v[[case]]==1)
    vv<-v[ix,]
    for(k in symptoms){
     # Only visits belonging to this case/control state can contribute a co-report.
     a<-aggregate(vv[[k]],list(pid=vv$pid),function(x)if(all(is.na(x)))NA_real_ else max(x,na.rm=TRUE))
     sym[[length(sym)+1]]<-data.frame(group=case,state=status,symptom=k,unique_people=nrow(a),valid=sum(!is.na(a$x)),
       hits=sum(a$x,na.rm=TRUE),percent=100*mean(a$x,na.rm=TRUE),visits=nrow(vv),visit_valid=sum(!is.na(vv[[k]])),
       visit_hits=sum(vv[[k]],na.rm=TRUE))
    }
   }
   sub<-v[which(v[[case]]==1|(v$any_ibd==0 & v$ever_ibd==0)),];sub$Y<-sub[[case]]
   sub$waveyear<-factor(sub$year)
   vv<-na.omit(sub[,c("pid","Y",symptoms,"age10","female","rural_2011","proxymark","waveyear")])
   design<-survey::svydesign(ids=~pid,weights=~1,data=vv)
   f<-survey::svyglm(reformulate(c(symptoms,"age10","female","rural_2011","proxymark","waveyear"),"Y"),design=design,family=quasibinomial())
   id<-paste("same_visit",case,sep="/")
   add(e,"coef",coef_table(id,coef(f),vcov(f),"OR"))
   add(e,"diag",data.frame(model=id,n=length(unique(vv$pid)),visits=nrow(vv),events=sum(vv$Y),convergence=as.integer(!f$converged),iterations=f$iter,
        method="same-visit logistic; person-cluster sandwich",condition_number=kappa(vcov(f))))
 }
 fwrite(rbindlist(counts),file.path(work,"w6_coverage.csv"));fwrite(rbindlist(sym),file.path(work,"w6_symptoms.csv"))
 save_collect(e,"wave6",work)
}
raw_bias<-function(d,panel,work){
  e<-collector();rows<-list()
  for(k in c("death","frailty","depression","adl","iadl","cvd")){
    ok<-complete.cases(d[,c("gi_2011","r1digeste")])
    for(x in c("gi_2011","r1digeste"))for(method in if(k=="death")c("cloglog","Weibull") else c("Weibull","FG_upper"))
      fitone(e,d,2011,k,x,3,method,paste("backfill",k,x,method,sep="/"),panel,common=ok)
  }
  save_collect(e,"rawbias",work)
  v<-as.data.frame(table(raw=d$gi_2011,harmonized=d$r1digeste,flag=d$r1digestf,useNA="ifany"));fwrite(v[v$Freq>0,],file.path(work,"reclass_baseline.csv"))
}

