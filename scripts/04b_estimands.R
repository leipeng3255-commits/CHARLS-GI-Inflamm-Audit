# Additional estimands. All participant-level files stay on the private APFS work volume.
clean_reference <- function(dd) {
  a <- dd$four_2011; b <- dd$four_2015; tr <- dd$gi_trajectory
  never <- ifelse(a==0 & b==0,0L,ifelse(a<=1 & b<=1,4L,5L))
  ifelse(tr==0 & (is.na(a)|is.na(b)),NA_integer_,ifelse(tr==0,never,tr))
}
baseline_models <- function(dd,cv,dir) {
  group <- ifelse(dd$gi_2011==0,0,1+dd$high_crp_2011+2*dd$anemia_2011)
  g <- dd$gi_pheno_main_2011
  parts <- tests <- strata <- list()
  st <- list(age60=as.integer(cv$age10>=0),female=cv$female,rural=cv$rural,
             ever_smoker=as.integer(as.character(cv$smoke)!="0"),bmi24=as.integer(cv$bmi5*5>=24),arthritis=cv$arthritis)
  for(k in c("death","frailty","iadl","cvd")) {
    f <- fit04(dd,2011,k,group,"components",co=cv)
    r <- f$rows
    contrast <- c(0,1,-1,0)
    u <- coef_table("components",setNames(sum(contrast*f$beta),"CRP_vs_anemia"),matrix(drop(contrast%*%f$V%*%contrast)))
    r2 <- r[2,]; r2[names(u)] <- u
    r2$ref_n <- r$group_n[3];r2$ref_events <- r$group_events[3]
    parts[[k]] <- rbind(r,r2)
    for(key in names(st)) {
      level <- st[[key]]
      joint <- fit04(dd,2011,k,g,key,co=cv,int=level)
      v<-joint$interaction_V;be<-joint$interaction_beta;stopifnot(length(be)==2)
      tests[[length(tests)+1]] <- data.frame(outcome=k,model=key,b1=be[1],b2=be[2],v11=v[1,1],v12=v[1,2],v22=v[2,2])
      for(j in 0:1){
        r <- fit04(dd,2011,k,g,key,co=cv,which_rows=level==j)$rows
        r$level<-j; strata[[length(strata)+1]]<-r
      }
    }
  }
  fwrite(rbindlist(parts),file.path(dir,"components.csv"))
  fwrite(rbindlist(tests),file.path(dir,"interaction.csv"))
  fwrite(rbindlist(strata),file.path(dir,"subgroup.csv"))
  fijob(dd,work,cv,dir)
  ev<-fread(file.path(work,"fi_events.csv"),data.table=FALSE)
  stopifnot(!anyDuplicated(ev$pid),all(dd$pid %in% ev$pid))
  dx<-cbind(dd,ev[match(dd$pid,ev$pid),setdiff(names(ev),"pid"),drop=FALSE])
  fl<-fread(file.path(work,"fi_long.csv"))
  estimates<-desc<-list()
  for(k in c("full","neither")){
    b<-fl[variant==k & year==2011];stopifnot(!anyDuplicated(b$pid))
    x<-b$FI[match(dd$pid,b$pid)]
    f<-fit04(dx,2011,k,g,k,extra=data.frame(FI0=x),co=cv,which_rows=x<.25)
    estimates[[k]]<-f$rows
    for(j in 0:2){
      v<-x[which(g==j & x<.25)]
      desc[[length(desc)+1]]<-data.frame(variant=k,group=j,n=length(v),mean=mean(v),sd=sd(v),median=median(v),q1=unname(quantile(v,.25)),q3=unname(quantile(v,.75)))
    }
  }
  fwrite(rbindlist(estimates),file.path(dir,"fi_adjusted.csv"));fwrite(rbindlist(desc),file.path(dir,"fi_description.csv"))
}
landmark_cif <- function(dd,cv,dir) {
  z<-endpoint(dd,2015,"frailty");ix<-which(valid04(z,"FG_upper") & complete.cases(cv));z<-z[ix,];co<-cv[ix,,drop=FALSE]
  group<-dd$gi_trajectory[ix]
  status<-ifelse(z$event==1,1,ifelse(z$death,2,0))
  time<-round(ifelse(status==1,z$R,ifelse(status==2,z$DR,z$L)),7)
  stopifnot(all(time>0),length(unique(group))==4)
  df<-data.frame(time,status=factor(status,levels=0:2,labels=c("censor","frailty","death")),pid=z$pid,grp=factor(group),co)
  fgd<-finegray(Surv(time,status)~.,df,etype="frailty",id=pid)
  form<-reformulate(c("grp",names(co)),"Surv(fgstart,fgstop,fgstatus)")
  fit<-coxph(form,data=fgd,weights=fgwt,cluster=pid,ties="breslow",control=coxph.control(iter.max=80))
  stopifnot(fit$iter<80,all(is.finite(coef(fit))))
  base<-basehaz(fit,centered=TRUE)
  grid<-sort(unique(c(0,base$time[base$time<=8],8)))
  h<-c(0,base$hazard)[1+findInterval(grid,base$time)]
  test<-cmprsk::cuminc(time,status,group=group)$Tests["1",]
  gray<-pchisq(test["stat"],test["df"],lower.tail=FALSE)
  curves<-lapply(0:3,function(j){
    pred<-data.frame(grp=factor(rep(j,nrow(co)),levels=0:3),co)
    risk<-predict(fit,newdata=pred,type="risk",reference="sample")
    data.frame(group=j,time=grid,CIF=vapply(h,function(h0)mean(-expm1(-h0*risk)),numeric(1)),
      gray_p=gray,n=sum(group==j),events=sum(group==j & status==1),deaths=sum(group==j & status==2),
      at_risk_8=sum(group==j & time>=8),last_time=max(time[group==j]))
  })
  fwrite(rbindlist(curves),file.path(dir,"cif.csv"))
}
landmark_splines <- function(dd,cv,dir) {
  # Landmark measurement and fixed WHO threshold reference; knots are exposure-only.
  x<-dd$hb_2015-ifelse(dd$sex_2015==1,13,12)
  kn<-as.numeric(quantile(x,c(.05,.35,.65,.95),na.rm=TRUE))
  basis<-function(x){
    tail3<-function(k)pmax(x-k,0)^3
    H<-function(j)(tail3(kn[j])-(kn[4]-kn[j])/(kn[4]-kn[3])*tail3(kn[3])+(kn[3]-kn[j])/(kn[4]-kn[3])*tail3(kn[4]))/(kn[4]-kn[1])^2
    cbind(hbLinear=x,hbCurve1=H(1),hbCurve2=H(2))
  }
  grid<-sort(unique(c(0,seq(quantile(x,.01,na.rm=T),quantile(x,.99,na.rm=T),length.out=151))))
  curves<-tests<-list()
  for(k in c("death","frailty")){
    z<-endpoint(dd,2015,k);ix<-which(valid04(z,primary04(k)) & is.finite(x)&complete.cases(cv));z<-z[ix,]
    X<-cbind(basis(x[ix]),model.matrix(~.,cv[ix,,drop=FALSE])[,-1,drop=FALSE]);w<-rep(1,nrow(z))
    f<-if(k=="death")grouped04(z,X,panel,2015,w) else weib04(z,X,w)
    i<-match(colnames(basis(0)),names(f$b));stopifnot(f$code==0,!anyNA(i))
    b<-f$b[i];V<-f$V[i,i,drop=FALSE];delta<-sweep(basis(grid),2,basis(0),"-")
    curves[[k]]<-data.frame(outcome=k,value=grid,beta=drop(delta%*%b),se=sqrt(pmax(0,rowSums((delta%*%V)*delta))),n=nrow(z),events=sum(z$event))
    tests[[k]]<-data.frame(outcome=k,b1=b[1],b2=b[2],b3=b[3],v11=V[1,1],v12=V[1,2],v13=V[1,3],v22=V[2,2],v23=V[2,3],v33=V[3,3],k1=kn[1],k2=kn[2],k3=kn[3],k4=kn[4])
  }
  fwrite(rbindlist(curves),file.path(dir,"spline.csv"));fwrite(rbindlist(tests),file.path(dir,"spline_wald.csv"))
}
upgrade_job <- function(d,y,s,work) {
  dd<-mi_inputs(d,y);obj<-readRDS(file.path(work,paste0("imp_",y,"_",s,".rds")))
  stopifnot(obj$iterations==60L,identical(dd$pid,obj$pid))
  cv<-obj$co;dir<-file.path(work,paste(y,s,sep="_"));dir.create(dir,showWarnings=FALSE)
  if(!file.exists(file.path(dir,"done"))){
    if(y==2011)baseline_models(dd,cv,dir) else {
      clean<-clean_reference(dd)
      z<-lapply(c("death","frailty"),function(k){
        rbind(fit04(dd,y,k,clean,"clean",co=cv)$rows,
              fit04(dd,y,k,dd$gi_trajectory,"same_sample_never",co=cv,which_rows=!is.na(clean))$rows)
      })
      fwrite(rbindlist(z),file.path(dir,"landmark.csv"))
      landmark_cif(dd,cv,dir);landmark_splines(dd,cv,dir)
    }
    file.create(file.path(dir,"done"))
  }
  if(!file.exists(file.path(dir,"main_done"))){
    mifits(d,y,s,work)
    if(y==2011){mi_extra_bias(d,s,work);binary_revision(d,s,work);sparse_stress(d,s,work)}
    file.create(file.path(dir,"main_done"))
  }
  TRUE
}

