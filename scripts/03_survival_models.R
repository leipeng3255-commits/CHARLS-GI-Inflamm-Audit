# Core fits share one individual-level risk-set constructor.
covars <- function(d,year,level,outcome) {
  g <- function(x) d[[paste0(x,"_",year)]]
  v <- data.frame(age10=(g("age")-60)/10, female=g("sex")-1)
  if(level>=2){
    v$rural<-g("rural");v$nonag_hukou<-as.numeric(g("hukou")!=1)
    v$education<-factor(g("education_harmonized"));v$married<-as.numeric(g("marital") %in% c(1,3))
    v$married[is.na(g("marital"))]<-NA
    v$log_cons<-g("log_consumption_pc");v$smoke<-factor(g("smoking_status"));v$drink<-g("drank_last_year");v$bmi5<-g("bmi_screened")/5
  }
  if(level>=3){
    ks<-c("hypertension","diabetes","dyslipidemia","heart","stroke","lung","liver","kidney","arthritis","asthma","memory")
    if(outcome=="cvd")ks<-setdiff(ks,c("heart","stroke"))
    for(k in ks)v[[k]]<-g(k)
  }
  v
}
endpoint <- function(d,y,k){
  t0<-d[[paste0("visit_lower_",y)]]
  dead<-d$death_event==1
  if(k=="death"){l<-d$death_t_left;r<-d$death_t_right;e<-as.integer(dead);risk<-rep(TRUE,nrow(d))}
  else{
    p<-paste0(if(y==2015)"lm_inc_" else "inc_",k,"_")
    l<-d[[paste0(p,"t_left")]];r<-d[[paste0(p,"t_right")]];e<-d[[paste0(p,"event")]]
    risk<-d[[paste0(p,"baseline_prevalent")]]==0
  }
  data.frame(pid=d$pid,L=pmax(0,l-t0),R=r-t0,event=e,eligible=risk,entry=t0,
             death=dead,DL=d$death_t_left-t0,DR=d$death_t_right-t0,conflict=d$death_time_conflict)
}
collector <- function(){e<-new.env(parent=emptyenv());e$coef<-list();e$diag<-list();e$interaction<-list();e}
add <- function(e,key,row)e[[key]][[length(e[[key]])+1L]]<-row
coef_table <- function(id,b,V,scale="HR"){
  se<-sqrt(pmax(0,diag(V)));lo<-b-1.959964*se;hi<-b+1.959964*se
  data.frame(model=id,term=names(b),beta=unname(b),se=unname(se),estimate=if(scale=="identity")b else exp(b),
    lower=if(scale=="identity")lo else exp(lo),upper=if(scale=="identity")hi else exp(hi),p=2*pnorm(-abs(b/se)),measure=scale,row.names=NULL)
}
wald <- function(b,V,g=nullvec(b)){z<-sum(g*b);s<-sqrt(drop(t(g)%*%V%*%g));c(z,s,2*pnorm(-abs(z/s)))}
nullvec<-function(b)setNames(rep(0,length(b)),names(b))
ix_result <- function(id,b,V){
  ix<-match(paste0("grp",1:3),names(b));stopifnot(!anyNA(ix))
  a<-exp(b[ix]);V<-V[ix,ix,drop=FALSE];rr<-a[3]-a[2]-a[1]+1
  den<-a[1]+a[2]-2;dg<-c(a[1],a[2],0)
  spec<-list(mult=c(b[ix[3]]-sum(b[ix[1:2]]),-1,-1,1),RERI=c(rr,-a[1],-a[2],a[3]),
             AP=c(rr/a[3],-a[1]/a[3],-a[2]/a[3],1-rr/a[3]),
             S=c((a[3]-1)/den,-(a[3]-1)*a[1]/den^2,-(a[3]-1)*a[2]/den^2,a[3]/den))
  rbindlist(lapply(names(spec),function(k){
    v<-unname(spec[[k]]);s<-sqrt(drop(v[-1]%*%V%*%v[-1]));lo<-v[1]-1.959964*s;hi<-v[1]+1.959964*s
    unstable<-k=="S" && abs(den)<=1.959964*sqrt(drop(dg%*%V%*%dg))
    data.frame(model=id,metric=k,estimate=if(k=="mult")exp(v[1]) else v[1],
        lower=if(k=="mult")exp(lo) else lo,upper=if(k=="mult")exp(hi) else hi,
        p=2*pnorm(-abs((v[1]-as.numeric(k=="S"))/s)),ratio_unstable=unstable)
  }))
}
# Grouped proportional hazards with person-specific interval durations.
# Interval-spanning deaths contribute S(L)-S(R), with no endpoint allocation.
grouped <- function(z,X,panel,y,wt){
  waves<-if(y==2011)2:6 else 4:6
  ends<-sapply(waves,function(j){v<-panel[panel$wave==j,];v$calendar_stop[match(z$pid,v$pid)]-z$entry})
  ends[,ncol(ends)]<-pmax(ends[,ncol(ends)],z$L,ifelse(z$event==1,z$R,0))
  starts<-cbind(0,ends[,-ncol(ends),drop=FALSE])
  exposure<-function(t)pmax(ends*0,pmin(ends,t)-starts)
  A<-exposure(z$L);D<-exposure(ifelse(z$event==1,z$R,z$L))-A
  ev<-which(z$event==1);K<-ncol(A);P<-ncol(X)
  obj<-function(par,mode=0L){
    rates<-exp(par[seq_len(K)]);eta<-drop(X%*%par[K+seq_len(P)]);ex<-exp(eta)
    h<-ex*drop(A%*%rates);dh<-ex[ev]*drop(D[ev,,drop=FALSE]%*%rates)
    if(mode==0)return(sum(wt*h)-sum(wt[ev]*log(-expm1(-dh))))
    w<-numeric(nrow(z));w[ev]<-1/expm1(pmin(dh,700))
    wave_score<-sweep((D*w-A)*ex,2,rates,"*")
    score<-cbind(wave_score,X*rowSums(wave_score))
    if(mode==2)return(score*wt)
    -colSums(score*wt)
  }
  init<-c(rep(log(sum(z$event)/sum(z$L+ifelse(z$event==1,(z$R-z$L)/2,0))),K),rep(0,P))
  fit<-nlminb(init,obj,function(x)obj(x,1),control=list(iter.max=180,eval.max=400,rel.tol=1e-10))
  H<-optimHess(fit$par,function(x)obj(x),function(x)obj(x,1));H<-(H+t(H))/2
  bread<-solve(H);V<-bread%*%crossprod(obj(fit$par,2))%*%bread
  b<-setNames(fit$par,c(paste0("log_rate_W",waves),colnames(X)))
  list(b=b,V=V,code=fit$convergence,iterations=fit$iterations,ll=-fit$objective,metric="HR",score=max(abs(obj(fit$par,1))),cond=kappa(H))
}
weib <- function(z,X,wt,weighted=FALSE){
  df<-data.frame(L=ifelse(z$L<=0,NA,z$L),R=z$R,X,check.names=FALSE)
  f<-survreg(Surv(L,R,type="interval2")~.,data=df,dist="weibull",weights=wt,robust=weighted,
             control=survreg.control(maxiter=150,rel.tolerance=1e-10))
  theta<-coef(f);s<-f$scale;p<-length(theta);J<-cbind(-diag(p)/s,theta/s)
  J<-rbind(J,c(rep(0,p),-1));b<-c(-theta/s,-log(s))
  names(b)<-c("log_baseline_rate",names(theta)[-1],"log_shape")
  V<-J%*%vcov(f)%*%t(J)
  list(b=b,V=V,code=as.integer(f$iter>=150||any(!is.finite(b))),iterations=f$iter,ll=f$loglik[2],
       metric="HR",score=NA_real_,cond=kappa(vcov(f)),llfit=f)
}
fg <- function(z,X,timing){
  comp<-z$event==0 & z$death;kind<-ifelse(z$event==1,1,ifelse(comp,2,0))
  ft<-ifelse(kind==1,if(timing=="upper")z$R else (z$L+z$R)/2,
            ifelse(kind==2,if(timing=="upper")z$DR else (z$DL+z$DR)/2,z$L))
  ft<-round(ft,7);stopifnot(all(ft>0))
  # finegray IPCW risk sets, Efron replaced by Breslow for common ascertainment times.
  df<-data.frame(t=ft,status=factor(kind,levels=0:2,labels=c("censor","outcome","death")),pid=z$pid,X,check.names=FALSE)
  fgd<-finegray(Surv(t,status)~.,data=df,etype="outcome",id=pid)
  form<-reformulate(colnames(X),"Surv(fgstart,fgstop,fgstatus)")
  f<-coxph(form,data=fgd,weights=fgwt,cluster=pid,ties="breslow",control=coxph.control(iter.max=80))
  list(b=coef(f),V=vcov(f),code=as.integer(f$iter>=80||anyNA(coef(f))),iterations=f$iter,ll=f$loglik[2],metric="sHR",score=NA_real_,cond=kappa(vcov(f)))
}
fitone <- function(e,d,y,k,exposure,level,method,id,panel,weight=NULL,common=NULL,inter=FALSE){
  z<-endpoint(d,y,k);group<-factor(d[[exposure]])
  co<-if(level>0)covars(d,y,level,k) else data.frame(row.names=seq_len(nrow(d)))
  design<-data.frame(grp=group,co)
  wt<-if(is.null(weight))rep(1,nrow(d)) else weight
  keep<-complete.cases(design)&!is.na(z$eligible)&z$eligible&z$conflict==0 & is.finite(wt)&wt>0
  isfg<-startsWith(method,"FG")
  valid<-is.finite(z$L)&((z$event==0&z$L>0)|(z$event==1&is.finite(z$R)&z$R>z$L))
  if(isfg)valid<-valid|(z$event==0 & z$death & is.finite(z$DR)&z$DR>0)
  keep<-keep&valid
  if(!is.null(common))keep<-keep&common
  keep[is.na(keep)]<-FALSE
  z<-z[keep,];v<-droplevels(design[keep,,drop=FALSE]);X<-model.matrix(~.,v)[,-1,drop=FALSE]
  wt<-wt[keep];wt<-wt/mean(wt)
  warnings<-character()
  f<-withCallingHandlers(switch(method,Weibull=weib(z,X,wt,!is.null(weight)),cloglog=grouped(z,X,panel,y,wt),FG_upper=fg(z,X,"upper"),FG_mid=fg(z,X,"mid")),warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")})
  stopifnot(all(is.finite(f$b)),all(is.finite(diag(f$V))))
  add(e,"coef",coef_table(id,f$b,f$V,f$metric))
  add(e,"diag",data.frame(model=id,year=y,outcome=k,exposure=exposure,adjustment=level,method=method,n=nrow(z),events=sum(z$event),competing=sum(z$event==0 & z$death),
     convergence=f$code,iterations=f$iterations,loglik=f$ll,score_norm=f$score,condition_number=f$cond,
     warnings=paste(unique(warnings),collapse=" | "),ESS=sum(wt)^2/sum(wt^2)))
  if(inter)add(e,"interaction",ix_result(id,f$b,f$V))
  invisible(f)
}
save_collect<-function(e,key,work){
  for(k in c("coef","diag","interaction"))if(length(e[[k]]))fwrite(rbindlist(e[[k]],fill=TRUE),file.path(work,paste0(key,"_",k,".csv")))
}
corejob <- function(k,d,panel,work){
  e<-collector()
  for(y in c(2011,2015)){
    dd<-if(y==2011)d else d[d$flag_paired_blood==1,]
    for(x in if(y==2011)c("gi_pheno_main_2011","four_2011") else "gi_trajectory"){
      for(l in if(y==2011)1:3 else 3){
        methods<-if(k=="death")c("cloglog","Weibull") else c("Weibull","FG_upper",if(l==3)"FG_mid")
        for(method in methods){
          id<-paste(y,k,x,paste0("M",l),method,sep="/")
          fitone(e,dd,y,k,x,l,method,id,panel,inter=x=="four_2011" && l==3)
        }
      }
    }
  }
  for(x in c("gi_pheno_main_2011","harm_pheno")){
    ok<-complete.cases(d[,c("gi_pheno_main_2011","harm_pheno")])
    for(method in if(k=="death")c("cloglog","Weibull") else c("Weibull","FG_upper")){
      fitone(e,d,2011,k,x,3,method,paste("backfill",k,x,method,sep="/"),panel,common=ok)
    }
  }
  save_collect(e,paste0("core_",k),work)
  TRUE
}

