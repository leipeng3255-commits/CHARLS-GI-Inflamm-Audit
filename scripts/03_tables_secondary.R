weighted_q<-function(x,w,p) {
 i<-order(x);x<-x[i];w<-w[i];s<-cumsum(w)/sum(w);vapply(p,function(t)x[which(s>=t)[1]],numeric(1))
}
pair_smd<-function(x,g,w,groups=levels(g)){
 pairs<-combn(groups,2,simplify=FALSE)
 sapply(pairs,function(ab){
    calc<-function(j){ii<-g==j;v<-x[ii];q<-w[ii]/sum(w[ii]);mu<-sum(q*v);c(mu,sum(q*(v-mu)^2))}
    a<-calc(ab[1]);b<-calc(ab[2]);den<-sqrt((a[2]+b[2])/2)
    if(den>0)(b[1]-a[1])/den else if(a[1]==b[1])0 else NA_real_
 })
}
tableone<-function(d,work){
  skew<-c("consumption_pc","log_consumption_pc","crp","tg","glu","crea","bun","ua","cysc","phr","tyg")
  continuous<-unique(c("age","bmi_screened","waist_cm_screened","sleep_hours","hb","hct","mcv","plt","wbc","hdl","ldl","tc","hba1c",skew))
  cats<-c("sex","rural","hukou","education_harmonized","marital","smoking_status","drank_last_year","pa_vigorous","pa_moderate","pa_light",
  "hypertension","diabetes","dyslipidemia","heart","stroke","lung","liver","kidney","arthritis","asthma","memory","anemia","high_crp","fasting_yes")
  for(weighted in c(FALSE,TRUE)){
    rows<-list()
    for(ex in c("gi_pheno_main_2011","four_2011")){
      gr<-factor(d[[ex]]);wt<-if(weighted)d$blood_weight_2011 else rep(1,nrow(d))
      for(k in c(continuous,cats)){
        raw<-d[[paste0(k,"_2011")]];keep<-!is.na(raw)&!is.na(gr)&is.finite(wt)&wt>0&!is.na(d$communityID)
        g<-droplevels(gr[keep]);v<-raw[keep];w<-wt[keep];psu<-d$communityID[keep]
        if(k %in% cats)v<-factor(v)
        des<-survey::svydesign(ids=~psu,weights=~w,data=data.frame(g,v,w,psu))
        test<-if(weighted){
          if(is.factor(v))survey::svychisq(~g+v,des,statistic="F")$p.value
          else if(k %in% skew)survey::svyranktest(v~g,des,test="KruskalWallis")$p.value
          else survey::regTermTest(survey::svyglm(v~g,des),~g)$p
        }else{
          if(is.factor(v))suppressWarnings(chisq.test(table(g,v)))$p.value
          else if(k %in% skew)kruskal.test(v~g)$p.value else oneway.test(v~g)$p.value
        }
        for(lev in if(is.factor(v))levels(v) else "all"){
          z<-if(is.factor(v))as.numeric(v==lev) else v
          sm<-pair_smd(z,g,w);pairs<-combn(levels(g),2)
          for(j in levels(g)){
            ii<-g==j;q<-w[ii];x<-z[ii];mu<-weighted.mean(x,q);sdw<-sqrt(sum(q*(x-mu)^2)/(sum(q)-sum(q^2)/sum(q)))
            quant<-if(weighted)weighted_q(x,q,c(.25,.5,.75)) else quantile(x,c(.25,.5,.75),names=FALSE)
            txt<-if(is.factor(v))sprintf("%d [%.2f%%]",sum(x),100*mu) else if(k %in% skew)sprintf("%.3f [%.3f, %.3f]",quant[2],quant[1],quant[3]) else sprintf("%.3f ± %.3f",mu,sdw)
            row<-data.frame(exposure=ex,variable=k,level=lev,group=j,n_total=sum(gr==j & wt>0,na.rm=TRUE),n_valid=sum(ii),n_missing=sum(gr==j & wt>0,na.rm=TRUE)-sum(ii),
               weight_sum=sum(q),n_level=if(is.factor(v))sum(x) else NA,weighted_level=if(is.factor(v))sum(q*x) else NA,
               mean=mu,sd=sdw,p25=quant[1],median=quant[2],p75=quant[3],display=txt,p=as.numeric(test),max_abs_SMD=max(abs(sm),na.rm=TRUE))
            for(h in seq_along(sm))row[[paste0("SMD_",pairs[1,h],"_",pairs[2,h])]]<-sm[h]
            rows[[length(rows)+1]]<-row
          }
        }
      }
    }
    fwrite(rbindlist(rows,fill=TRUE),file.path(work,if(weighted)"table1_weighted.csv" else "table1_unweighted.csv"))
  }
}
iptw<-function(d,panel,work){
  cov<-covars(d,2011,3,"death");v<-data.frame(grp=factor(d$gi_pheno_main_2011),cov)
  ok<-complete.cases(v);v<-droplevels(v[ok,]);dd<-d[ok,]
  ps<-nnet::multinom(grp~.,v,trace=FALSE,Hess=TRUE,maxit=500,reltol=1e-10)
  pr<-predict(ps,type="probs");p<-pr[cbind(seq_len(nrow(v)),as.integer(v$grp))];pg<-prop.table(table(v$grp))
  raw<-as.numeric(pg[v$grp])/p;limits<-quantile(raw,c(.01,.99));wt<-pmin(pmax(raw,limits[1]),limits[2])
  X<-model.matrix(~.,v[,-1,drop=FALSE])[,-1,drop=FALSE]
  bal<-rbindlist(lapply(colnames(X),function(k){
    a<-pair_smd(X[,k],v$grp,rep(1,nrow(v)));b<-pair_smd(X[,k],v$grp,wt)
    data.frame(variable=k,pair=c("0-1","0-2","1-2"),before=a,after=b)
  }))
  fwrite(bal,file.path(work,"iptw_balance.csv"))
  s<-summary(ps);B<-s$coefficients;se<-s$standard.errors
  rows<-rbindlist(lapply(seq_len(nrow(B)),function(j)data.frame(group=rownames(B)[j],term=colnames(B),beta=B[j,],se=se[j,],lower=B[j,]-1.96*se[j,],upper=B[j,]+1.96*se[j,],p=2*pnorm(-abs(B[j,]/se[j,])))))
  fwrite(rows,file.path(work,"propensity_coefficients.csv"))
  fwrite(rbindlist(lapply(c("all",levels(v$grp)),function(g){
    i<-if(g=="all")rep(TRUE,nrow(v)) else v$grp==g
    data.frame(group=g,n=sum(i),ESS=sum(wt[i])^2/sum(wt[i]^2),min_observed_ps=min(p[i]),max_observed_ps=max(p[i]),
      w_min=min(raw[i]),w_max=max(raw[i]),trim_p01=limits[1],trim_p99=limits[2],n_clipped=sum(wt[i]!=raw[i]),convergence=ps$convergence,
      loglik=as.numeric(logLik(ps)),max_abs_SMD=max(abs(bal$after)),terms_over_01=length(unique(bal$variable[abs(bal$after)>=.1])))
  })),file.path(work,"iptw_diagnostics.csv"))
  e<-collector()
  for(k in c("death","frailty","depression","cvd"))for(method in if(k=="death")c("cloglog","Weibull") else "Weibull")
      fitone(e,dd,2011,k,"gi_pheno_main_2011",0,method,paste("IPTW",k,method,sep="/"),panel,weight=wt)
  save_collect(e,"iptw",work)
}
splinejob<-function(k,d,work){
  e<-collector();rows<-list();curves<-list()
  for(g in 0:1)for(bio in c("cummean_log_crp","cummean_hb","cummean_phr","cummean_tyg")){
    dd<-d[which(d$flag_paired_blood==1 & d$gi_2015==g),];z<-endpoint(dd,2015,k)
    x<-dd[[bio]];co<-covars(dd,2015,3,k)
    ok<-complete.cases(co)&is.finite(x)&z$conflict==0 & z$eligible & is.finite(z$L)&((z$event==0&z$L>0)|(z$event==1&is.finite(z$R)&z$R>z$L))
    ok[is.na(ok)]<-FALSE;x<-x[ok];z<-z[ok,];co<-droplevels(co[ok,]);X<-model.matrix(~.,co)[,-1,drop=FALSE]
    tfit<-function(B,tag){
      xx<-if(is.null(B))X else cbind(X,B)
      f<-weib(z,xx,rep(1,length(x)));id<-paste("spline",k,g,bio,tag,sep="/")
      add(e,"coef",coef_table(id,f$b,f$V))
      add(e,"diag",data.frame(model=id,n=length(x),events=sum(z$event),convergence=f$code,iterations=f$iterations,loglik=f$ll,condition_number=f$cond))
      f
    }
    null<-tfit(NULL,"null");linear<-tfit(matrix(x,ncol=1,dimnames=list(NULL,"linear")),"linear")
    fits<-list();knots<-list();basis<-function(x,kn)splines::ns(x,knots=kn[-c(1,length(kn))],Boundary.knots=range(kn),intercept=FALSE)
    for(j in 3:4){
      kn<-as.numeric(quantile(x,if(j==3)c(.1,.5,.9) else c(.05,.35,.65,.95)));knots[[as.character(j)]]<-kn
      B<-basis(x,kn);colnames(B)<-paste0("rcs",seq_len(ncol(B)));fits[[as.character(j)]]<-tfit(B,paste0("k",j))
    }
    AICs<-sapply(fits,function(f)-2*f$ll+2*length(f$b));j<-as.integer(names(which.min(AICs)));kn<-knots[[as.character(j)]];best<-fits[[as.character(j)]]
    jj<-grep("^rcs",names(best$b));beta<-best$b[jj];ref<-median(x);grid<-seq(quantile(x,.01),quantile(x,.99),length.out=151)
    B<-sweep(basis(grid,kn),2,as.numeric(basis(ref,kn)),"-")
    lp<-drop(B%*%beta);se<-sqrt(pmax(0,rowSums((B%*%best$V[jj,jj,drop=FALSE])*B)))
    evalf<-function(v)drop(basis(v,kn)%*%beta);h<-diff(range(kn))*1e-5
    roots<-function(fn){xs<-seq(min(kn)+2*h,max(kn)-2*h,length.out=151);v<-sapply(xs,fn);ii<-which(head(v,-1)*tail(v,-1)<0);if(!length(ii))return(NA_character_)
      paste(signif(sapply(ii,function(i)uniroot(fn,c(xs[i],xs[i+1]))$root),6),collapse=";")}
    rows[[length(rows)+1]]<-data.frame(outcome=k,GI_2015=g,marker=bio,n=length(x),events=sum(z$event),knots=j,knot_values=paste(signif(kn,7),collapse=";"),
      AIC3=AICs[1],AIC4=AICs[2],p_overall=pchisq(2*(best$ll-null$ll),j-1,lower.tail=FALSE),p_nonlinear=pchisq(2*(best$ll-linear$ll),j-2,lower.tail=FALSE),
      stationary=roots(function(t)(evalf(t+h)-evalf(t-h))/(2*h)),inflection=roots(function(t)(evalf(t+h)-2*evalf(t)+evalf(t-h))/h^2),reference=ref)
    curves[[length(curves)+1]]<-data.frame(outcome=k,GI_2015=g,marker=bio,value=grid,HR=exp(lp),lower=exp(lp-1.96*se),upper=exp(lp+1.96*se))
  }
  fwrite(rbindlist(rows),file.path(work,paste0("spline_tests_",k,".csv")));fwrite(rbindlist(curves),file.path(work,paste0("spline_curve_",k,".csv")))
  save_collect(e,paste0("spline_",k),work);TRUE
}

