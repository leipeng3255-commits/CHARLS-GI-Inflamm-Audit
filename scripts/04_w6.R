auc04<-function(dat,fold){
 pred<-numeric(nrow(dat))
 for(j in 1:5){train<-dat[fold!=j,,drop=FALSE];f<-firth_fit(train);pred[fold==j]<-predict(f,newdata=dat[fold==j,,drop=FALSE],type='response')}
 a<-pred[dat$Y==1];b<-pred[dat$Y==0];cmp<-outer(a,b,"-");h<-(cmp>0)+.5*(cmp==0)
 A<-mean(h);se<-sqrt(var(rowMeans(h))/length(a)+var(colMeans(h))/length(b))
 c(auc=A,se=se,lo=max(0,A-qnorm(.975)*se),hi=min(1,A+qnorm(.975)*se),brier=mean((dat$Y-pred)^2))
}
rate04<-function(v){n<-sum(!is.na(v));s<-sum(v,na.rm=TRUE);p<-binom.test(s,n);c(n=n,cases=s,rate=s/n,lower=p$conf.int[1],upper=p$conf.int[2])}
wave04<-function(d,work){
 v<-fread(file.path(work,'visits.csv'),data.table=FALSE)
 q<-fread(file.path(work,'w6_diag.csv'),data.table=FALSE)
 v<-merge(v,q,by=c('pid','year'));stopifnot(!anyDuplicated(v[c('pid','year')]))
 proxy<-v$pid[v$proxy %in% 1];v$proxyflag<-as.numeric(v$proxy %in% 1)
 vv<-merge(v,d[,c('pid','age_2011','sex_2011','rural_2011')],by='pid');summ<-list();coeff<-list();au<-list();cross<-list();pure<-list();lab<-list()
 symptoms<-c('constipation','diarrhea','indigestion','gastritis','antibiotic','malnutrition')
 for(scope in c('all','nonproxy_visits','never_proxy_person')){
   vis<-switch(scope,all=vv,nonproxy_visits=vv[vv$proxyflag==0,],never_proxy_person=vv[!vv$pid %in% proxy,])
   vis$ever<-ave(vis$any_ibd,vis$pid,FUN=function(x)as.numeric(any(x==1,na.rm=TRUE)))
   agg<-aggregate(vis[c('uc','cd','any_ibd','ibd_diag')],list(pid=vis$pid),function(x)if(all(is.na(x)))NA_real_ else max(x,na.rm=TRUE))
   dd<-merge(d,agg,by='pid')
   for(k in c('uc','cd','any_ibd','ibd_diag')){
     if(scope=='all')stopifnot(isTRUE(all.equal(dd[[k]],as.numeric(dd[[paste0('w6_',if(k=='ibd_diag')'ibd_with_gi_diag' else k)]]),check.attributes=FALSE)))
     for(y in c(2011,2015)){
       sub<-if(y==2011)dd else dd[dd$flag_paired_blood==1,]
       rr<-rate04(sub[[k]]);summ[[length(summ)+1]]<-data.frame(scope=scope,outcome=k,year=y,t(rr),positive_proxy_visits=sum(vv$proxyflag),proxy_people=length(unique(proxy)))
     }
   }
   vis$age10<-(vis$age_2011+vis$year-2011-65)/10;vis$female<-vis$sex_2011-1;vis$waveyear<-factor(vis$year)
   for(k in c('uc','cd','any_ibd')){
     sub<-vis[which(vis[[k]]==1|(vis$any_ibd==0 & vis$ever==0)),];sub$Y<-sub[[k]]
     vars<-c(symptoms,'age10','female','rural_2011','waveyear',if(scope=='all')'proxyflag')
     dat<-na.omit(sub[,c('Y','pid',vars)]);design<-survey::svydesign(ids=~pid,weights=~1,data=dat)
     f<-survey::svyglm(reformulate(vars,'Y'),design=design,family=quasibinomial());stopifnot(f$converged)
     r<-coef_table(scope,coef(f),vcov(f),'OR');r$outcome<-k;r$people<-length(unique(dat$pid));r$visits<-nrow(dat);r$positive_visits<-sum(dat$Y)
     cross[[length(cross)+1]]<-r
   }
   sub<-dd[dd$flag_paired_blood==1,]
   co<-covars(sub,2015,2,'death')[,c('age10','female','rural','education','smoke')]
   for(origin in c('proximal_2015','cumulative_mean')){
     markers<-data.frame(logCRP=sub$log_crp_2015,Hb=sub$hb_2015,MCV10=sub$mcv_2015/10,PLT50=sub$plt_2015/50,PHR5=sub$phr_2015/5)
     if(origin=='cumulative_mean')markers<-(markers+data.frame(logCRP=sub$log_crp_2011,Hb=sub$hb_2011,MCV10=sub$mcv_2011/10,PLT50=sub$plt_2011/50,PHR5=sub$phr_2011/5))/2
     for(k in c('uc','cd','any_ibd','ibd_diag'))for(nm in c(names(markers),'joint_CBC','joint_PHR')){
        xs<-switch(nm,joint_CBC=c('logCRP','Hb','MCV10','PLT50'),joint_PHR=c('logCRP','MCV10','PHR5'),nm)
        dat<-na.omit(data.frame(Y=sub[[k]],markers[,xs,drop=FALSE],co));f<-firth_fit(dat)
        r<-coef_table(nm,coef(f),vcov(f),'OR');r$scope<-scope;r$outcome<-k;r$origin<-origin;r$n<-nrow(dat);r$cases<-sum(dat$Y);coeff[[length(coeff)+1]]<-r
        set.seed(2026);fold<-integer(nrow(dat));for(j in 0:1){ii<-which(dat$Y==j);fold[ii]<-sample(rep(1:5,length.out=length(ii)))}
        ac<-auc04(dat,fold);au[[length(au)+1]]<-data.frame(scope=scope,origin=origin,model=nm,outcome=k,n=nrow(dat),cases=sum(dat$Y),t(ac))
     }
   }
   for(k in c('uc','any_ibd')){
    pos<-vis[which(vis[[k]]==1),];ctrl<-vis[which(vis$ever==0 & vis$any_ibd==0),]
    screen<-function(z){
      z$clear<-as.integer(z$gastritis==0 & z$antibiotic==0)
      aa<-aggregate(z$clear,list(pid=z$pid),function(x)c(any_clear=any(x==1,na.rm=TRUE),all_clear=all(!is.na(x)&x==1),missing=any(is.na(x)),any_flag=any(x==0,na.rm=TRUE)))
      data.frame(pid=aa$pid,aa$x)
    }
    aa<-screen(pos);bb<-screen(ctrl)
    pure[[length(pure)+1]]<-data.frame(scope=scope,outcome=k,positive=nrow(aa),gastritis_people=length(unique(pos$pid[which(pos$gastritis==1)])),
      antibiotic_people=length(unique(pos$pid[which(pos$antibiotic==1)])),any_flag=sum(aa$any_flag),missing_without_flag=sum(aa$missing & !aa$any_flag),
      at_least_one_clean=sum(aa$any_clear),all_positive_visits_clean=sum(aa$all_clear),control_clean=sum(bb$all_clear))
    for(y in c(2011,2015)){
     grp<-ifelse(d$pid %in% aa$pid[aa$all_clear],1,ifelse(d$pid %in% bb$pid[bb$all_clear],0,NA))
     co<-covars(d,y,2,'death')[,c('age10','female','rural','education','smoke')]
     for(mark in c('crp','high_crp','anemia')){
      x<-d[[paste0(mark,'_',y)]];g<-grp[!is.na(grp)&is.finite(x)];xx<-x[!is.na(grp)&is.finite(x)]
      dat<-na.omit(data.frame(Y=grp,marker=if(mark=='crp')log(x) else x,co));f<-firth_fit(dat);r<-coef_table(mark,coef(f),vcov(f),'OR');r<-r[r$term=='marker',]
      desc<-function(z)if(mark=='crp')paste(signif(quantile(z,c(.5,.25,.75)),4),collapse=' / ') else sprintf('%d/%d (%.2f%%)',sum(z),length(z),100*mean(z))
      r$scope<-scope;r$outcome<-k;r$year<-y;r$n_case<-sum(g==1);r$n_ctrl<-sum(g==0);r$case_value<-desc(xx[g==1]);r$control_value<-desc(xx[g==0])
      r$crude_p<-if(mark=='crp')wilcox.test(xx~g,exact=FALSE)$p.value else fisher.test(table(g,xx))$p.value
      r$adjusted_n<-nrow(dat);r$adjusted_cases<-sum(dat$Y);lab[[length(lab)+1]]<-r
     }
    }
   }
 }
 for(nm in c('summ','coeff','au','cross','pure','lab'))fwrite(rbindlist(get(nm),fill=TRUE),file.path(work,paste0('wave_',nm,'.csv')))
 TRUE
}

