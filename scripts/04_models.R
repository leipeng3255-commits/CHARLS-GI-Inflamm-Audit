# Step 3 的区间分组似然，扩展社区聚类方差、W2延迟入组与逐人影响值。
grouped04 <- function(z,X,panel,y,wt,cluster=NULL){
  waves<-if(y==2011)2:6 else if(y==2013)3:6 else 4:6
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
  bread<-solve(H);influence<-obj(fit$par,2)%*%bread;V<-if(is.null(cluster))crossprod(influence) else crossprod(rowsum(influence,cluster))*length(unique(cluster))/(length(unique(cluster))-1)
  b<-setNames(fit$par,c(paste0("log_rate_W",waves),colnames(X)))
  colnames(influence)<-names(b)
  list(b=b,V=V,influence=influence,code=fit$convergence,iterations=fit$iterations,ll=-fit$objective,metric="HR",score=max(abs(obj(fit$par,1))),cond=kappa(H))
}

weib04<-function(z,X,w,cluster=NULL,infl=FALSE){
 df<-data.frame(L=ifelse(z$L<=0,NA,z$L),R=z$R,X,check.names=FALSE)
 f<-if(is.null(cluster))survreg(Surv(L,R,type='interval2')~.,df,dist='weibull',x=infl,y=TRUE,control=survreg.control(maxiter=150,rel.tolerance=1e-10)) else
   survreg(Surv(L,R,type='interval2')~.,df,weights=w,cluster=cluster,robust=TRUE,dist='weibull',control=survreg.control(maxiter=150,rel.tolerance=1e-10))
 th<-coef(f);p<-length(th);J<-rbind(cbind(-diag(p)/f$scale,th/f$scale),c(rep(0,p),-1))
 b<-setNames(c(-th/f$scale,-log(f$scale)),c("log_baseline_rate",names(th)[-1],"log_shape"))
 inf<-if(infl)residuals(f,type="dfbeta",rsigma=TRUE)%*%t(J)
 if(!is.null(inf))colnames(inf)<-names(b)
 list(b=b,V=J%*%vcov(f)%*%t(J),code=as.integer(f$iter>=150),iterations=f$iter,metric="HR",influence=inf)
}
valid04<-function(z,method){
 v<-is.finite(z$L)&((z$event==0 & z$L>0)|(z$event==1 & is.finite(z$R)&z$R>z$L))
 if(method=="FG_upper")v<-v|(z$event==0 & z$death & is.finite(z$DR)&z$DR>0)
 v & z$eligible & z$conflict==0
}
primary04<-function(k)if(k=="death")"cloglog" else "Weibull"
fit04<-function(d,y,k,x,tag,method=primary04(k),co=NULL,extra=NULL,which_rows=NULL,w=NULL,int=NULL,lag=FALSE,infl=FALSE){
 z<-endpoint(d,y,k);if(is.null(co))co<-covars(d,y,3,k)
 if(k=='cvd')co<-co[,setdiff(names(co),c('heart','stroke')),drop=FALSE]
 v<-data.frame(grp=factor(x),co)
 if(!is.null(extra))v<-cbind(v,extra)
 if(!is.null(int))v$stratum<-int
 if(lag){
   enter<-d$visit_lower_2013;dt<-enter-z$entry
   ok<-is.finite(dt)&dt>0 & if(k=="death") is.finite(d$death_last_alive)&d$death_last_alive>=enter else d[[paste0(if(k=="iadl")"iadl_common5" else k,"_2013")]]==0 & (is.na(d[[paste0("inc_",k,"_first_year")]])|d[[paste0("inc_",k,"_first_year")]]>2013)
   if(k=="death")ok<-ok & (is.na(d$death_ascertainment_year)|d$death_ascertainment_year>2013)
   z$eligible<-z$eligible&ok;z$L<-pmax(z$L-dt,0);z$R<-z$R-dt;z$DL<-z$DL-dt;z$DR<-z$DR-dt;z$entry<-enter
 }
 keep<-valid04(z,method)&complete.cases(v)
 if(!is.null(which_rows))keep<-keep&which_rows
 if(!is.null(w))keep<-keep&is.finite(w)&w>0&!is.na(d$communityID)
 ix<-which(keep);v<-droplevels(v[ix,,drop=FALSE]);z<-z[ix,]
 v<-v[,vapply(v,function(s)length(unique(s))>1,logical(1)),drop=FALSE]
 X<-model.matrix(if(is.null(int))~. else ~.+grp:stratum,v)
 qrX<-qr(X);X<-X[,sort(qrX$pivot[seq_len(qrX$rank)]),drop=FALSE];X<-X[,colnames(X)!="(Intercept)",drop=FALSE]
 wt<-if(is.null(w))rep(1,nrow(z)) else w[ix]/mean(w[ix]);cl<-if(!is.null(w))d$communityID[ix]
 warn<-character()
 f<-withCallingHandlers(switch(method,cloglog=grouped04(z,X,panel,if(lag)2013 else y,wt,cl),Weibull=weib04(z,X,wt,cl,infl),FG_upper=fg(z,X,"upper")),warning=function(a){warn<<-c(warn,conditionMessage(a));invokeRestart('muffleWarning')})
 stopifnot(f$code==0,all(is.finite(f$b)),all(is.finite(f$V)))
 i<-grep("^grp[0-9]+$",names(f$b));stopifnot(length(i)>0)
 full<-coef_table(tag,f$b,f$V,f$metric);r<-full[i,];r$year<-y;r$outcome<-k;r$method<-method;r$n<-nrow(z);r$events<-sum(z$event);r$iterations<-f$iterations
 r$ref_n<-sum(v$grp==0);r$ref_events<-sum(z$event[v$grp==0]);r$group_n<-as.integer(table(v$grp)[sub("grp","",r$term)])
 r$group_events<-as.integer(tapply(z$event,v$grp,sum)[sub("grp","",r$term)]);r$warning<-paste(unique(warn),collapse=" | ")
 wi<-grep("grp.*:stratum",names(f$b))
 if(length(wi))r$interaction_p<-pchisq(drop(crossprod(f$b[wi],solve(f$V[wi,wi,drop=FALSE],f$b[wi]))),length(wi),lower.tail=FALSE)
 list(interaction_beta=f$b[wi],interaction_V=f$V[wi,wi,drop=FALSE],rows=r,full=full,V=f$V[i,i,drop=FALSE],pid=z$pid,influence=if(infl)f$influence[,i,drop=FALSE],beta=f$b[i])
}
mifits<-function(d,y,seed,work){
 dd<-mi_inputs(d,y);imp<-readRDS(file.path(work,paste0("imp_",y,"_",seed,".rds")));stopifnot(identical(dd$pid,imp$pid))
 cv<-imp$co;res<-list();sh<-list()
 exposures<-if(y==2011)c("gi_pheno_main_2011","four_2011") else "gi_trajectory"
 for(x in exposures){
  for(k in if(x=="four_2011")c("death","frailty","depression","adl","iadl","cvd","nco") else c("death","frailty","depression","adl","iadl","cvd",if(y==2011)"nco")){
   for(method in if(k=="death")c("cloglog","Weibull") else c("Weibull","FG_upper")){
    f<-fit04(dd,y,k,dd[[x]],x,method,cv);res[[length(res)+1]]<-f$rows
   }
  }
 }
 if(y==2011){
  raw<-dd$gi_2011;harm<-dd$r1digeste;ax<-dd$axis_2011
  ph<-function(g)ifelse(g==0,0,1+ax)
  scenarios<-list(raw=ph(raw),up=ph(ifelse(raw==0&harm==1,1,raw)),down=ph(ifelse(raw==1&harm==0,0,raw)),harm=ph(harm))
  common<-complete.cases(as.data.frame(scenarios))
  for(k in c('death','frailty','depression','adl','iadl','cvd')){
   fs<-lapply(names(scenarios),function(nm)fit04(dd,y,k,scenarios[[nm]],paste0("revision_",nm),co=cv,which_rows=common,infl=TRUE))
   for(f in fs)res[[length(res)+1]]<-f$rows
   stopifnot(all(vapply(fs,function(f)identical(f$pid,fs[[1]]$pid),logical(1))))
   for(nm in c("total","up_only","down_only","up_shapley","down_shapley")){
    w<-switch(nm,total=c(-1,0,0,1),up_only=c(-1,1,0,0),down_only=c(-1,0,1,0),up_shapley=c(-.5,.5,-.5,.5),down_shapley=c(-.5,-.5,.5,.5))
    be<-Reduce(`+`,Map(function(f,a)f$beta*a,fs,w));inf<-Reduce(`+`,Map(function(f,a)f$influence*a,fs,w))
    ss<-sqrt(colSums(inf^2));sh[[length(sh)+1]]<-data.frame(model=nm,term=names(be),year=y,outcome=k,method=primary04(k),n=fs[[1]]$rows$n[1],events=fs[[1]]$rows$events[1],beta=as.numeric(be),se=ss)
   }
  }
 }
 fwrite(rbindlist(res,fill=TRUE),file.path(work,paste0("fit_",y,"_",seed,".csv")))
 if(length(sh))fwrite(rbindlist(sh),file.path(work,paste0("shift_",seed,".csv")))
 TRUE
}

