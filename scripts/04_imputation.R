# MICE binary sampler for the landmark cohort. Proper normal prior stabilizes separation.
mice.impute.ridgelogit<-function(y,ry,x,wy=NULL,...){
 if(is.null(wy))wy<-!ry
 X<-as.matrix(x);mu<-colMeans(X[ry,,drop=FALSE]);sdx<-apply(X[ry,,drop=FALSE],2,sd);sdx[!is.finite(sdx)|sdx<1e-9]<-1
 X<-cbind(1,sweep(sweep(X,2,mu,"-"),2,sdx,"/"));obs<-X[ry,,drop=FALSE];v<-as.numeric(as.character(y[ry]))
 pen<-c(.01,rep(1/2.5^2,ncol(X)-1));b<-numeric(ncol(X));b[1]<-qlogis((sum(v)+.5)/(length(v)+1))
 penalty_loss<-function(eta,coef)sum(pmax(eta,0)+log1p(exp(-abs(eta)))-v*eta)+sum(pen*coef^2)/2
 for(it in 1:100){
   eta<-drop(obs%*%b);pr<-plogis(eta);H<-crossprod(obs,obs*(pr*(1-pr)));diag(H)<-diag(H)+pen
   grad<-drop(crossprod(obs,v-pr))-pen*b;delta<-solve(H,grad)
   if(sum(grad*delta)<1e-8)break
   step<-1;oldloss<-penalty_loss(eta,b);direction<-drop(obs%*%delta)
   while(penalty_loss(eta+step*direction,b+step*delta)>oldloss-.0001*step*sum(grad*delta)){
     step<-step/2;if(step<1e-12)stop("Binary imputation line search failed")
   }
   b<-b+step*delta
 }
 if(it==100)stop("Binary imputation iteration limit")
 draw<-b+backsolve(chol(H),rnorm(length(b)))
 as.integer(runif(sum(wy))<plogis(drop(X[wy,,drop=FALSE]%*%draw)))
}
make_aux<-function(d,y){
 c<-covars(d,y,3,"death");a<-data.frame(exposure=factor(d[[if(y==2011)"gi_pheno_main_2011" else "gi_trajectory"]]))
 if(y==2011){
   a$axis<-factor(ifelse(is.na(d$axis_2011),2,d$axis_2011))
   a$revision<-factor(ifelse(is.na(d$r1digeste),2,d$r1digeste))
 }
 for(k in c("death","frailty","depression","adl","iadl","cvd","nco")){
   z<-endpoint(d,y,k);status<-ifelse(is.na(z$eligible)|!z$eligible,3,ifelse(is.na(z$event),3,z$event))
   a[[paste0(k,"_event")]]<-factor(status)
   tt<-ifelse(z$event==1,z$R,z$L);tt[!is.finite(tt)]<-0
   a[[paste0(k,"_time")]]<-tt
 }
 list(cov=c,aux=a)
}
mi_inputs<-function(d,y){d[which(if(y==2011)!is.na(d$gi_pheno_main_2011) else d$flag_paired_blood==1 & !is.na(d$gi_trajectory)),]}
mi_chain<-function(d,y,idx,work,iterations=30L,prospective_cvd=FALSE){
 d<-mi_inputs(d,y);u<-make_aux(d,y);cv<-u$cov
 dat<-cbind(cv,u$aux);met<-setNames(rep("",ncol(dat)),names(dat))
 for(k in names(cv))if(anyNA(cv[[k]])){
   lev<-sort(unique(na.omit(cv[[k]])))
   if(is.factor(cv[[k]])){met[k]<-if(length(lev)>2)"polyreg" else "logreg"}
   else if(all(lev %in% c(0,1))){met[k]<-"ridgelogit";dat[[k]]<-factor(dat[[k]],levels=c(0,1))}
   else met[k]<-"pmm"
 }
 pr<-mice::make.predictorMatrix(dat);pr[met=="",]<-0
 if(prospective_cvd){
   # Eligibility for incident CVD encodes prevalent heart disease or stroke.
   # Keep the other outcomes and follow-up auxiliaries for these two targets.
   pr[intersect(c("heart","stroke"),rownames(pr)),c("cvd_event","cvd_time")]<-0
 }
 # Discrete outcomes are observed auxiliary variables, never imputation targets.
 res<-mice::mice(dat,m=1,maxit=iterations,method=met,predictorMatrix=pr,seed=idx,printFlag=FALSE)
 comp<-mice::complete(res)[,names(cv),drop=FALSE]
 for(k in names(cv))if(!is.factor(cv[[k]])&&is.factor(comp[[k]]))comp[[k]]<-as.numeric(as.character(comp[[k]]))
 stopifnot(!anyNA(comp))
 trace<-as.data.frame(as.table(res$chainMean));names(trace)<-c("variable","iteration","chain","mean")
 trace<-trace[is.finite(trace$mean),];trace$seed<-idx;trace$year<-y
 logs<-res$loggedEvents;if(!is.null(logs)){logs$seed<-idx;logs$year<-y}
 saveRDS(list(co=comp,trace=trace,logged=logs,methods=met,iterations=as.integer(iterations),pid=d$pid),file.path(work,paste0("imp_",y,"_",idx,".rds")),compress=FALSE)
 TRUE
}
seeds04<-function(){set.seed(2026);sample.int(.Machine$integer.max,20)}
runmi<-function(d,work){
 tasks<-expand.grid(y=c(2011,2015),seed=seeds04())
 checkparallel(seq_len(nrow(tasks)),function(i)mi_chain(d,tasks$y[i],tasks$seed[i],work),4)
}

