#!/usr/bin/env Rscript
# NHANES 2009–2010 external instrument benchmark. All person-level data stay in memory.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
project <- dirname(dirname(normalizePath(script)))
out <- file.path(project, "results", "nhanes_benchmark")
dir.create(out, showWarnings=FALSE)
.libPaths(c(file.path(project,".runtime","Rlib-4.6"), .libPaths()))
suppressPackageStartupMessages({
  library(data.table)
  library(survey)
  library(haven)
  library(brglm2)
  library(writexl)
})
options(survey.lonely.psu="adjust", survey.adjust.domain.lonely=FALSE)
setDTthreads(1)
raw <- Sys.getenv("NHANES_ARCHIVE", "")
sections <- c(DEMO_F="Demographics", ARQ_F="Questionnaire", CRP_F="Laboratory",
              CBC_F="Laboratory", BMX_F="Examination", SMQ_F="Questionnaire",
              BHQ_F="Questionnaire", RXQ_RX_F="Questionnaire", RXQ_DRUG="Questionnaire")
paths <- setNames(file.path(raw,"raw_xpt",sections,
                     ifelse(names(sections)=="RXQ_DRUG","1988","2009"),
                     paste0(names(sections),".xpt")),names(sections))
paths["LMF"] <- file.path(raw,"linked_mortality/public_2019/NHANES_2009_2010_MORT_2019_PUBLIC.dat")
stopifnot(all(file.exists(paths)))
read_x <- function(key, cols=NULL) {
  a <- as.data.table(read_xpt(paths[[key]]))
  if (!is.null(cols)) a <- a[, ..cols]
  a
}
d <- read_x("DEMO_F",c("SEQN","SDMVPSU","SDMVSTRA","WTINT2YR","WTMEC2YR","RIDAGEYR","RIAGENDR","RIDRETH1","DMDEDUC2","RIDEXPRG"))
stopifnot(nrow(d)==10537L,!anyDuplicated(d$SEQN),all(d$WTINT2YR>0))
files <- list(ARQ_F=c("ARQ125C","ARQ125D","ARQ135C","ARQ135D"),CRP_F="LBXCRP",
              CBC_F=c("LBXHGB","LBXMCVSI","LBXPLTSI"),BMX_F="BMXBMI",
              SMQ_F=c("SMQ020","SMQ040"),BHQ_F=c("BHQ060","BHQ080","BHQ090"))
join_one <- function(base, ext) {
  stopifnot(!anyDuplicated(ext$SEQN),all(ext$SEQN %in% base$SEQN))
  ans <- merge(base,ext,by="SEQN",all.x=TRUE,sort=FALSE)
  stopifnot(identical(as.numeric(ans$SEQN),as.numeric(base$SEQN)))
  ans
}
for (name in names(files)) d <- join_one(d,read_x(name,c("SEQN",files[[name]])))
# Public-use LMF fixed columns per NCHS supplied read-in program, interview origin.
lmf <- readLines(paths[["LMF"]])
field <- function(a,b) as.integer(replace(trimws(substr(lmf,a,b)),trimws(substr(lmf,a,b)) %in% c("", "."),NA))
mort <- data.table(SEQN=field(1,6),eligible=field(15,15),dead=field(16,16),months=field(43,45))
stopifnot(setequal(mort$SEQN,d$SEQN),mort[eligible==1,all(dead %in% 0:1 & months>=0)])
d <- join_one(d,mort)
yn <- function(x) fifelse(x==1,1L,fifelse(x==2,0L,NA_integer_))
d[, ':='(UC=yn(ARQ125C),CD=yn(ARQ125D),scopeUC=yn(ARQ135C),scopeCD=yn(ARQ135D))]
d[, ':='(IBD=as.integer(UC==1|CD==1),UC_scope=as.integer(UC==1 & scopeUC==1),
          CD_scope=as.integer(CD==1 & scopeCD==1))]
d[, IBD_scope:=as.integer(UC_scope==1|CD_scope==1)]
d[, nonIBD:=as.integer(IBD==0)]
d[, ':='(age=as.numeric(RIDAGEYR),sex=factor(RIAGENDR),race=factor(RIDRETH1),
         education=factor(fcase(DMDEDUC2 %in% 1:2,"less_HS",DMDEDUC2==3,"HS",
                                DMDEDUC2 %in% 4:5,"post_HS")),
         smoke=factor(fcase(SMQ020==2,"never",SMQ020==1 & SMQ040==3,"former",
                            SMQ020==1 & SMQ040 %in% 1:2,"current")),
         bmi=as.numeric(BMXBMI),crp=as.numeric(10*LBXCRP),hb=as.numeric(LBXHGB),
         mcv=as.numeric(LBXMCVSI),plt=as.numeric(LBXPLTSI))]
stopifnot(all(d$crp[!is.na(d$crp)]>0))
d[, ':='(logCRP=log(crp),highCRP=as.integer(crp>3),
         anemia=as.integer(fcase(RIAGENDR==1,hb<13, RIDEXPRG==1,hb<11,
              RIAGENDR==2 & (RIDEXPRG %in% 2 | age>=45),hb<12,
              RIAGENDR==2 & hb<11,TRUE, RIAGENDR==2 & hb>=12,FALSE)))]
indicator <- function(x,valid,positive) fifelse(x %in% valid,as.integer(x %in% positive),NA_integer_)
d[, ':='(diarrhea_freq=indicator(BHQ090,1:5,1:2),diarrhea_stool=indicator(BHQ060,1:7,6:7),
         constipation_freq=indicator(BHQ080,1:5,1:2),constipation_stool=indicator(BHQ060,1:7,1:2))]
d[, ':='(diarrhea_both=as.integer(diarrhea_freq==1 & diarrhea_stool==1),
          constipation_both=as.integer(constipation_freq==1 & constipation_stool==1))]
# RX aggregation: distinguish negative reports, unidentifiable products, and observed target drugs.
rx <- read_x("RXQ_RX_F")
dict <- read_x("RXQ_DRUG")
stopifnot(!anyDuplicated(dict$RXDDRGID))
rx <- merge(rx,dict,by="RXDDRGID",all.x=TRUE,suffixes=c("_report","_dict"),sort=FALSE)
rx[, name:=toupper(trimws(RXDDRUG_dict))]
rx[, classes:=apply(.SD,1,function(x) paste(unique(x[!is.na(x)&x!=""]),collapse=" | ")),
   .SDcols=grep("^RXD[DI]CN",names(rx),value=TRUE)]
ibd_pattern <- "\\b(MESALAMINE|MESALAZINE|SULFASALAZINE|BALSALAZIDE|OLSALAZINE|AZATHIOPRINE|MERCAPTOPURINE|METHOTREXATE|BUDESONIDE|INFLIXIMAB|ADALIMUMAB|CERTOLIZUMAB)(\\b|$)"
ab_classes <- c("AMINOGLYCOSIDES","CEPHALOSPORINS","GLYCOPEPTIDE ANTIBIOTICS",
 "LINCOMYCIN DERIVATIVES","MACROLIDE DERIVATIVES","MISCELLANEOUS ANTIBIOTICS",
 "PENICILLINS","QUINOLONES","SULFONAMIDES","TETRACYCLINES","H. PYLORI ERADICATION AGENTS",
 "LEPROSTATICS","ANTITUBERCULOSIS AGENTS")
rx[, antibiotic_class:=Reduce("|",lapply(.SD,function(x) x %in% ab_classes)),
   .SDcols=grep("^RXD[DI]CN",names(rx),value=TRUE)]
rx[, local_route:=grepl("TOPICAL|OPHTHALMIC|OTIC PREPARATIONS|VAGINAL|NASAL PREPARATIONS|RESPIRATORY INHALANT",classes) |
                    grepl("TOPICAL|OPHTHALMIC| OTIC| NASAL|INHALATION",name)]
rx[, ibd_rx_hit:=grepl(ibd_pattern,name) & !local_route & !grepl("FORMOTEROL",name)]
rx[, abx_hit:=(antibiotic_class | grepl("\\b(METRONIDAZOLE|TINIDAZOLE|NITROFURANTOIN|TRIMETHOPRIM|FOSFOMYCIN)\\b",name)) &
                !local_route & !grepl("\\b(RIFAXIMIN|METHENAMINE)\\b",name)]
# Class-only reports imply an unknown ingredient; class-level antibacterial hits remain identifiable.
rx[, unknown_name:=is.na(name)|name==""|grepl("UNSPECIFIED",name)]
person_flag <- function(use,hit,unknown) {
  if (any(use==1 & hit,na.rm=TRUE)) return(1L)
  if (all(use %in% 2L)) return(0L)
  if (!all(use %in% 1L) || any(unknown)) return(NA_integer_)
  0L
}
med <- rx[,.(ibd_rx=person_flag(RXDUSE,ibd_rx_hit,unknown_name),
             antibiotics=person_flag(RXDUSE,abx_hit,unknown_name)),by=SEQN]
d <- join_one(d,med)
rx_audit <- rx[RXDUSE==1 & (ibd_rx_hit|abx_hit|unknown_name|grepl("BUDESONIDE|RIFAXIMIN",name)),
   .(records=.N,people=uniqueN(SEQN)),by=.(RXDDRGID,RXDDRUG_report,classes,ibd_rx_hit,abx_hit,unknown_name)]
stopifnot(sum(d$UC,na.rm=TRUE)==53,sum(d$CD,na.rm=TRUE)==11,
          sum(d$UC_scope,na.rm=TRUE)==35,sum(d$CD_scope,na.rm=TRUE)==10)
dfull <- as.data.frame(d)
int <- svydesign(ids=~SDMVPSU,strata=~SDMVSTRA,weights=~WTINT2YR,nest=TRUE,data=dfull)
mec <- svydesign(ids=~SDMVPSU,strata=~SDMVSTRA,weights=~WTMEC2YR,nest=TRUE,data=dfull[dfull$WTMEC2YR>0,])
endpoints <- c("UC","CD","IBD","UC_scope","CD_scope","IBD_scope")
groups <- c("nonIBD",endpoints)
symptoms <- c("diarrhea_freq","diarrhea_stool","diarrhea_both","constipation_freq","constipation_stool","constipation_both")
adjust <- c("age","sex","race","education","smoke","bmi")
tables <- list()
put <- function(sheet,...) {
  tables[[sheet]] <<- c(tables[[sheet]],list(data.table(domain=domain,...)))
}
slice <- function(des,keep) des[which(keep %in% TRUE),]


# Prevalences: NCHS Korn–Graubard beta limits with capped, df-adjusted effective N.
prop <- function(sheet,des,var,group) {
  z <- slice(des,!is.na(des$variables[[var]]))
  x <- z$variables[[var]]
  n <- length(x)
  if (!n) return(put(sheet,group=group,variable=var,n=0,notes="No valid response"))
  k <- sum(x)
  f <- reformulate(var)
  m <- svymean(f,z)
  v <- as.numeric(vcov(m))
  w <- as.numeric(coef(m))
  df <- degf(z)
  ci <- c(NA_real_,NA_real_)
  ne <- NA_real_
  rel <- "zero variance, boundary or df=0; design-based CI unavailable"
  if (0<w && w<1 && v>0 && df>0) {
    ne <- min(n,w*(1-w)/v)
    adj <- min(n,w*(1-w)/v*(qt(.975,n-1)/qt(.975,df))^2)
    ci <- c(qbeta(.025,adj*w,adj*(1-w)+1),qbeta(.975,adj*w+1,adj*(1-w)))
    width <- diff(ci)
    rel <- if (min(n,ne)<30 || width>=.30 || (width>.05 && width/w>1.30)) "suppress in population reporting" else if (df<8) "review: df<8" else "passes proportion screen"
  }
  ciu <- binom.test(k,n)$conf.int
  put(sheet,group=group,variable=var,n=n,events=k,df_design=df,raw_pct=100*k/n,
      raw_lo=100*ciu[1],raw_hi=100*ciu[2],weighted_pct=100*w,weighted_lo=100*ci[1],
      weighted_hi=100*ci[2],n_eff=ne,reliability=rel)
}
ratio <- function(des,uc,cd) {
  z <- slice(des,complete.cases(des$variables[,c(uc,cd)]))
  x <- as.matrix(z$variables[,c(uc,cd)])
  mean2 <- svymean(reformulate(c(uc,cd)),z)
  for (method in c("Interview Taylor","Unweighted paired delta")) {
    survey_method <- method=="Interview Taylor"
    b <- if (survey_method) coef(mean2) else colMeans(x)
    V <- if (survey_method) vcov(mean2) else cov(x)/nrow(x)
    gradient <- c(1/b[1],-1/b[2])
    se <- sqrt(drop(t(gradient)%*%V%*%gradient))
    df <- if (survey_method) degf(z) else nrow(x)-1
    dif <- log(b[1]/b[2])
    limits <- exp(dif+c(-1,1)*qt(.975,df)*se)
    put("A_subtype_ratio",group=uc,variable=cd,method=method,denominator="Both items valid",n=nrow(x),uc_denom=nrow(x),cd_denom=nrow(x),
        uc_n=sum(x[,1]),cd_n=sum(x[,2]),dual_n=sum(x[,1]*x[,2]),df_design=degf(z),df_test=df,
        estimate=exp(dif),lower=limits[1],upper=limits[2],p=2*pt(-abs(dif/se),df))
  }
}
ratio_marginal <- function(des,uc,cd) {
  a <- des$variables[[uc]]
  b <- des$variables[[cd]]
  z <- update(des,pos_u=as.integer(a %in% 1),known_u=as.integer(!is.na(a)),
              pos_c=as.integer(b %in% 1),known_c=as.integer(!is.na(b)))
  z <- slice(z,!is.na(a)|!is.na(b))
  spec <- ~pos_u+known_u+pos_c+known_c
  vals <- as.matrix(z$variables[,all.vars(spec)])
  survey_means <- svymean(spec,z)
  for (method in c("Interview Taylor","Unweighted paired delta")) {
    weighted <- method=="Interview Taylor"
    m <- if (weighted) coef(survey_means) else colMeans(vals)
    V <- if (weighted) vcov(survey_means) else cov(vals)/nrow(vals)
    signs <- c(1,-1,-1,1)
    logratio <- sum(signs*log(m))
    grad <- signs/m
    se <- sqrt(drop(t(grad)%*%V%*%grad))
    df <- if (weighted) degf(z) else nrow(vals)-1
    ci <- exp(logratio+c(-1,1)*qt(.975,df)*se)
    put("A_subtype_ratio",group=uc,variable=cd,method=method,denominator="Each item valid",
        n=nrow(vals),uc_denom=sum(vals[,2]),cd_denom=sum(vals[,4]),uc_n=sum(vals[,1]),cd_n=sum(vals[,3]),
        dual_n=sum(vals[,1]*vals[,3]),df_design=degf(z),df_test=df,estimate=exp(logratio),
        lower=ci[1],upper=ci[2],p=2*pt(-abs(logratio/se),df))
  }
}
continuous <- function(z,var,g) {
  z <- slice(z,!is.na(z$variables[[var]]))
  x <- z$variables[[var]]
  n <- length(x)
  f <- reformulate(var)
  if (n<2) return(put("B_blood",group=g,variable=var,n=n,notes="Insufficient subjects"))
  if (var=="hb") {
    m <- svymean(f,z)
    ci <- as.numeric(confint(m,df=degf(z)))
    raw <- mean(x)
    raw_ci <- raw+c(-1,1)*qt(.975,n-1)*sd(x)/sqrt(n)
    put("B_blood",group=g,variable=var,statistic="mean and SD",n=n,df_design=degf(z),
        raw=raw,raw_sd=sd(x),raw_lo=raw_ci[1],raw_hi=raw_ci[2],weighted=as.numeric(m),
        weighted_sd=sqrt(as.numeric(svyvar(f,z))),weighted_lo=ci[1],weighted_hi=ci[2])
  } else {
    q <- as.numeric(quantile(x,c(.25,.5,.75),type=1))
    w <- svyquantile(f,z,c(.25,.5,.75),ci=TRUE,interval.type="beta",df=degf(z))
    mat <- w[[1]]
    rank <- qbinom(.025,n,.5)
    raw_ci <- if (rank>0) sort(x)[c(rank,n-rank+1)] else c(NA,NA)
    put("B_blood",group=g,variable=var,statistic="median and quartiles",n=n,df_design=degf(z),
        raw=q[2],raw_q1=q[1],raw_q3=q[3],raw_lo=raw_ci[1],raw_hi=raw_ci[2],
        weighted=mat[2,1],weighted_q1=mat[1,1],weighted_q3=mat[3,1],
        weighted_lo=mat[2,2],weighted_hi=mat[2,3])
  }
}
fit_effect <- function(sheet,des,outcome,predictor,group,covariates=adjust) {
  vars <- c(outcome,predictor,covariates)
  z <- slice(des,complete.cases(des$variables[,vars]))
  y <- z$variables[[outcome]]
  formula <- reformulate(c(predictor,covariates),outcome)
  for (method in c("MEC svyglm","Unweighted Firth")) {
    weighted <- method=="MEC svyglm"
    msg <- character()
    ans <- tryCatch(withCallingHandlers({
      if (length(unique(y))!=2 || length(unique(z$variables[[predictor]]))<2) stop("No variation")
      if (weighted && length(unique(z$variables[[predictor]]))==2 &&
          any(table(z$variables[[predictor]],y)==0)) stop("Zero cell in focal contrast; infinite survey MLE")
      fit <- if (weighted) svyglm(formula,z,family=quasibinomial()) else
        glm(formula,z$variables,family=binomial(),method=brglm2::brglmFit,type="AS_mean")
      if (!weighted && !fit$converged) {
        msg <- c("Initial step failed; retried with damped steps")
        fit <- glm(formula,z$variables,family=binomial(),method=brglm2::brglmFit,
                   control=brglmControl(type="AS_mean",slowit=.2,maxit=600))
      }
      b <- unname(coef(fit)[predictor])
      se <- sqrt(vcov(fit)[predictor,predictor])
      df <- if (weighted) fit$df.residual else Inf
      if (weighted && (any(abs(coef(fit))>15,na.rm=TRUE) || any(fitted(fit)<1e-10 | fitted(fit)>1-1e-10))) {
        msg <- c(msg,"sparse cells / extreme fitted probabilities; exploratory")
      }
      if (!fit$converged || !is.finite(se) || !is.finite(b) || df<=0) stop("Nonestimable or nonconverged")
      if (weighted && abs(b)>15) stop("Focal coefficient separated; no finite survey OR")
      ci <- exp(b+c(-1,1)*qt(.975,df)*se)
      list(estimate=exp(b),lower=ci[1],upper=ci[2],p=2*pt(-abs(b/se),df),
           df_test=if (weighted) df else NA_real_,converged=fit$converged,iterations=fit$iter)
    },warning=function(w){msg<<-c(msg,conditionMessage(w));invokeRestart("muffleWarning")}),
    error=function(e){msg<<-c(msg,conditionMessage(e));list(estimate=NA_real_,converged=FALSE)})
    do.call(put,c(list(sheet,group=group,variable=outcome,predictor=predictor,method=method,
                       n=length(y),events=sum(y),df_design=degf(z),
                       notes=paste(unique(msg),collapse=" / ")),ans))
  }
}
auc_cv <- function(des,outcome) {
  # Conditional, participant-level DeLong variance with half credit for ties, fixed orientation.
  model_vars <- c("logCRP","hb","mcv","plt","age","sex","race","education","smoke")
  z <- slice(des,complete.cases(des$variables[,c(outcome,model_vars)]))
  a <- z$variables
  y <- a[[outcome]]
  set.seed(2026)
  fold <- integer(length(y))
  for (k in 0:1) {
    ii <- which(y==k)
    fold[ii] <- sample(rep(1:5,length.out=length(ii)))
  }
  preds <- rep(NA_real_,length(y))
  for (j in 1:5) {
    tr <- fold!=j
    fit <- glm(reformulate(model_vars,outcome),a[tr,],family=binomial(),
               method=brglm2::brglmFit,type="AS_mean")
    stopifnot(fit$converged)
    preds[!tr] <- predict(fit,a[!tr,],type="response")
  }
  pos <- preds[y==1]
  neg <- preds[y==0]
  stopifnot(!anyNA(preds),length(pos)>=2,length(neg)>=2)
  delta <- outer(pos,neg,"-")
  cmp <- (delta>0)+.5*(delta==0)
  auc <- mean(cmp)
  se <- sqrt(var(rowMeans(cmp))/length(pos)+var(colMeans(cmp))/length(neg))
  ci <- pmax(0,pmin(1,auc+c(-1,1)*qnorm(.975)*se))
  put("B_AUC",group=outcome,method="Unweighted 5-fold Firth; conditional DeLong",n=nrow(a),events=sum(y),df_design=degf(z),
      estimate=auc,lower=ci[1],upper=ci[2],p=2*pnorm(-abs((auc-.5)/se)),
      fold_cases=paste(tabulate(fold[y==1],5),collapse="/"))
}
for (lo in c(20,45)) {
  domain <- sprintf("%d-69",lo)
  interview <- subset(int,age>=lo & age<=69)
  exam <- subset(mec,age>=lo & age<=69)
  for (src in c("interview","exam")) {
    zz <- get(src)
    put("Design",method=src,full_n=if (src=="interview") nrow(int) else nrow(mec),
        n=nrow(zz),psus=nrow(unique(zz$cluster)),strata=nrow(unique(zz$strata)),df_design=degf(zz))
  }
  for (var in c("BHQ080","BHQ090","BHQ060")) {
    valid <- if (var=="BHQ060") 1:7 else 1:5
    for (g in c("IBD","nonIBD")) {
      z <- slice(exam,exam$variables[[g]]==1)
      for (k in valid) {
        z$variables$category <- indicator(z$variables[[var]],valid,k)
        prop("C_item_codes",z,"category",paste(g,var,k,sep=" / "))
      }
    }
  }
  for (g in endpoints) prop("A_prevalence",interview,g,"All eligible respondents")
  for (g in c("UC","CD","IBD")) {
    z <- slice(interview,interview$variables[[g]]==1)
    prop("A_colonoscopy",z,paste0(g,"_scope"),g)
  }
  ratio_marginal(interview,"UC","CD")
  ratio_marginal(interview,"UC_scope","CD_scope")
  ratio(interview,"UC","CD")
  ratio(interview,"UC_scope","CD_scope")
  for (g in groups) {
    z <- slice(exam,exam$variables[[g]]==1)
    for (var in c("crp","hb","mcv","plt")) continuous(z,var,g)
    for (var in c("highCRP","anemia")) prop("B_blood_percent",z,var,g)
    for (var in c(symptoms,"ibd_rx","antibiotics")) prop("C_symptoms_Rx",z,var,g)
    if (g!="nonIBD") {
      a <- slice(interview,interview$variables[[g]]==1)
      v <- a$variables
      obs <- v$eligible==1 & !is.na(v$dead) & !is.na(v$months)
      put("D_mortality",group=g,case_n=nrow(a),n=sum(obs),excluded=sum(!obs),
          events=sum(v$dead[obs]),person_months=sum(v$months[obs]),person_years=sum(v$months[obs])/12,
          df_design=degf(a))
    }
  }
  for (g in endpoints) {
    # Etiologic marker comparison: cases vs participants explicitly negative for both subtypes.
    z <- slice(exam,exam$variables[[g]]==1 | exam$variables$nonIBD==1)
    for (marker in c("logCRP","highCRP")) fit_effect("B_adjusted_OR",z,g,marker,"vs nonIBD")
    # Screening/discrimination uses all known positives and negatives for that endpoint.
    auc_cv(exam,g)
    if (g=="CD") fit_effect("B_joint_CD",exam,g,"logCRP","Table 4A joint CBC; known CD status",c("hb","mcv","plt","age","sex","race","education","smoke"))
  }
  for (g in c("UC","CD","IBD")) {
    z <- slice(exam,exam$variables[[g]]==1 | exam$variables$nonIBD==1)
    for (var in c(symptoms,"ibd_rx","antibiotics")) fit_effect("C_adjusted_OR",z,var,g,"vs nonIBD")
  }
}


res <- lapply(tables,rbindlist,fill=TRUE,use.names=TRUE)
# Separate the Table 4A predictions from the individual and joint log-CRP coefficients.
ct <- file.path(project,"results","tables")
prior <- function(name) fread(file.path(ct,paste0(name,".csv")))
base_auc <- prior("05_baseline_oof_auc")[,origin:="baseline_2011"]
joint_auc <- prior("04_W6_OOF_AUC")[scope=="all" & model=="joint_CBC"]
charls <- rbindlist(list(base_auc,joint_auc),fill=TRUE)[,
   .(origin,outcome,metric="Table 4A joint CBC AUC",n,cases,estimate=auc,lower=lo,upper=hi,p=NA_real_)]
charls_or <- prior("04_W6_OR")[origin=="cumulative_mean" & scope=="all" & outcome=="cd" &
               term=="logCRP" & model %in% c("logCRP","joint_CBC"),
             .(origin,outcome,metric=paste(model,"log-CRP OR"),n,cases,estimate,lower,upper,p)]
res$CHARLS_reference <- rbindlist(list(charls,charls_or))
res$C_drug_coding <- rx_audit[order(-ibd_rx_hit,-abx_hit,-records)]
res$Inputs <- data.table(module=names(paths),path=substring(unname(paths),nchar(raw)+2L),md5=unname(tools::md5sum(paths)))
res$Software <- data.table(package=c("R","survey","brglm2","data.table","writexl","haven"),
  version=c(as.character(getRversion()),sapply(c("survey","brglm2","data.table","writexl","haven"),function(k) as.character(packageVersion(k)))))
# Machine-readable workbook and its same-stem, lossless long-form CSV companion.
# One summary line per estimand. Non-applicable columns are blank, never zero-filled.
for (key in names(res)) {
  for (j in names(res[[key]])) {
    col <- res[[key]][[j]]
    if (is.double(col) && any(!is.finite(col))) set(res[[key]],which(!is.finite(col)),j,NA_real_)
  }
}
stopifnot(nrow(res$A_prevalence)==12,nrow(res$A_subtype_ratio)==16,
          nrow(res$B_blood)==56,nrow(res$B_blood_percent)==28,nrow(res$B_adjusted_OR)==48,
          nrow(res$B_AUC)==12,nrow(res$C_symptoms_Rx)==112,nrow(res$D_mortality)==12)
# Verify every reported interview prevalence against a direct weighted calculation.
for (i in seq_len(nrow(res$A_prevalence))) {
  row <- res$A_prevalence[i]
  age_floor <- as.integer(sub("-69","",row$domain))
  keep <- d$age>=age_floor & d$age<=69 & !is.na(d[[row$variable]])
  values <- d[[row$variable]][keep]
  stopifnot(length(values)==row$n, sum(values)==row$events,
            abs(weighted.mean(values,d$WTINT2YR[keep])*100-row$weighted_pct)<1e-9)
}
prefix <- file.path(out,"06c_nhanes_benchmark")
write_xlsx(res,paste0(prefix,".xlsx"))
fwrite(rbindlist(res,idcol="sheet",fill=TRUE,use.names=TRUE),paste0(prefix,".csv"),bom=TRUE)
fmt <- function(x, digits=3) ifelse(is.na(x),"—",formatC(x,format="f",digits=digits))
ci <- function(x,l,u,digits=3) paste0(fmt(x,digits)," [",fmt(l,digits),", ",fmt(u,digits),"]")
pv <- function(x) ifelse(is.na(x),"—",formatC(x,format="g",digits=4))
md <- function(tab) {
  clean <- function(x) gsub("|"," / ",gsub("[\r\n]+"," ",as.character(x)),fixed=TRUE)
  lines <- apply(as.data.frame(lapply(tab,clean),check.names=FALSE),1,
                 function(x) paste0("| ",paste(x,collapse=" | ")," |"))
  c(paste0("| ",paste(names(tab),collapse=" | ")," |"),
    paste0("| ",paste(rep("---",ncol(tab)),collapse=" | ")," |"),lines)
}
report <- character()
section <- function(title,text=NULL,tab=NULL) {
  report <<- c(report,"",paste0("## ",title),"",text,if(!is.null(text)) "",
              if(!is.null(tab)) md(tab))
}
report <- c("# NHANES 2009–2010 与 CHARLS Wave 6 问卷设计的外部对照",
            "", "External instrument benchmark for digestive disease ascertainment")
section("可直接引用的结果 · Results for the manuscript")
for (a in unique(res$Design$domain)) {
  point <- res$B_adjusted_OR[domain==a & variable=="CD" & predictor=="logCRP" & method=="MEC svyglm"]
  pr <- res$A_prevalence[domain==a & variable=="IBD"]
  ratio1 <- res$A_subtype_ratio[domain==a & group=="UC" & method=="Interview Taylor" & denominator=="Each item valid"]
  ac <- res$B_AUC[domain==a & group=="CD"]
  de <- res$D_mortality[domain==a & group=="IBD"]
  ce <- res$D_mortality[domain==a & group=="IBD_scope"]
  line <- sprintf("**%s 岁。** 自报 IBD %d/%d，加权患病率 %s%%，UC:CD 患病率比 %s。log(CRP) 每增加 1 单位，CD 加权 aOR %s，P=%s（%d/%d）。CD 折外 AUC %s。自报 IBD 中 %d 人死亡，%.2f 人年；诊断时做过镜检的 IBD 中 %d 人死亡，%.2f 人年。",
     a,pr$events,pr$n,ci(pr$weighted_pct,pr$weighted_lo,pr$weighted_hi,2),
     ci(ratio1$estimate,ratio1$lower,ratio1$upper,2),ci(point$estimate,point$lower,point$upper,2),
     pv(point$p),point$events,point$n,ci(ac$estimate,ac$lower,ac$upper),
     de$events,de$person_years,ce$events,ce$person_years)
  report <- c(report,line,"",
    sprintf("**Ages %s.** The adjusted survey odds ratio for Crohn's disease per unit higher log(CRP) was %s (P=%s, %d cases). The cross-validated CD AUC was %s. Among %d linked participants with either diagnosis, %d deaths accrued over %.2f person-years.",
        a,ci(point$estimate,point$lower,point$upper,2),pv(point$p),point$events,
        ci(ac$estimate,ac$lower,ac$upper),de$n,de$events,de$person_years),"")
}
for (a in unique(res$Design$domain)) {
  j <- res$B_joint_CD[domain==a & method=="MEC svyglm"]
  med <- res$C_symptoms_Rx[domain==a & variable=="ibd_rx" & group=="IBD"]
  ctrl <- res$C_symptoms_Rx[domain==a & variable=="ibd_rx" & group=="nonIBD"]
  report <- c(report,sprintf("**%s · 联合模型与用药。** 加入 Hb、MCV 和 PLT 的联合模型中，CD 的 log-CRP 加权 aOR 为 %s，P=%s。IBD 相关处方在 IBD 组和非 IBD 组分别记录于 %d/%d 与 %d/%d 人；多适应证药物只作为旁证。",
       a,ci(j$estimate,j$lower,j$upper,2),pv(j$p),med$events,med$n,ctrl$events,ctrl$n),"",
       sprintf("In ages %s, the joint-marker survey OR for CD was %s (P=%s). The interval included 1. Listed medications had several indications; their use does not independently confirm IBD.",
       a,ci(j$estimate,j$lower,j$upper,2),pv(j$p)),"")
}
ref <- charls_or[metric=="joint_CBC log-CRP OR"]
report <- c(report,sprintf("NHANES 的同次访谈/体检与 CHARLS 的多年后自报对应不同的时间窗。CHARLS 累积血检联合模型的 CD log-CRP aOR 为 %s，P=%s。NHANES 的正向 CD 系数与较低或不精确的 AUC 可以并存。病例稀少，正向关联不能推断任一问卷的灵敏度、特异度或误分类率；UC 和总体 IBD 的加权区间须分别解读。",
    ci(ref$estimate,ref$lower,ref$upper,2),pv(ref$p)),
    "", "The survey-weighted CD association had the opposite direction to the prospective CHARLS coefficient. The surveys differ in population, timing, covariates and ascertainment. No between-study interaction or diagnostic accuracy against a clinical reference standard was estimated.")
section("样本与方法 · Design and definitions",c(
"1. 从全部 DEMO_F 受访者建立访谈设计；MEC 设计仅排除体检权重为零者。年龄限制、可用数据、病例亚群均在设计对象内取域。PSU=SDMVPSU，层=SDMVSTRA，嵌套，Taylor 线性化；lonely PSU=adjust，域内沿用 survey 的标准子总体处理。df_design 为各有效域实际 PSU 数减层数。加权 OR 的检验使用拟合对象残差自由度。两年龄域嵌套，结果相关。",
"2. ARQ125C/D 的 1/2 为医生或其他卫生专业人员曾告知有病/无病，7/9/缺失未知。任一明确阳性即 Any IBD，两项均阴性才为非 IBD。scope 为患者自报诊断时接受结肠镜（ARQ135C/D），无病者跳题；病例中的确认率仅以状态可判定者为分母。两亚型可重叠。主患病率比使用各题有效分母；另列两题共同应答者的结果。配对 log-delta 区间计入同人相关性。",
"3. 加权比例为 %，区间为带设计自由度和有效样本量修正的 Korn–Graubard 区间；原始比例用精确二项区间。可靠性列供发表筛选，suppress 的值仅供内部审计。边界或无可用设计方差的加权区间留空；未加权区间仍可计算。其他描述性点估计无检验假设。比例表的 events 为分子，n 为有效分母。",
"4. CRP=10×LBXCRP（mg/L），高 CRP 严格 >3 mg/L；Hb（g/dL）、MCV（fL）、PLT（10⁹/L）。贫血阈值为男性 13、非孕女性 12、孕妇 11，严格小于。公开妊娠状态限 20–44 岁；45 岁以上按非孕处理。20–44 岁妊娠未知且 Hb 在 [11,12) 时记未知。连续量列出均值±个体 SD 或中位数 [Q1,Q3]；另列均值/中位数的 95% CI。未加权中位数区间用二项秩，调查中位数区间反演加权分布函数。",
"5. CRP 模型将各病例组与两亚型明确阴性者比较，调整连续年龄、性别、RIDRETH1 五类族裔、教育（未完成高中/高中/高中后）、吸烟（从未/曾经/目前）、连续 BMI。症状与药物模型以症状/药物为因变量，以亚型为自变量。所有模型用各自完全病例；报告 svyglm quasi-binomial 设计稳健 t-Wald 和 brglm2 AS_mean 无权重 Firth 正态 Wald 区间。附表注明分离/稀疏及收敛情况；多重比较 P 为名义双侧值。",
"6. AUC 对标 Table 4A：逐受试者、按结局分层五折、固定种子 2026、训练折 Firth 模型、折外概率与固定正向 DeLong 95% CI（条件于折外评分，未计重新训练及调查聚类的不确定性）。采用 logCRP、Hb、MCV、PLT、年龄、性别、族裔、教育、吸烟；CHARLS 原协变量含城乡，NHANES 公共文件无对应城乡字段。预测分母为该结局状态已知、预测因子齐全者，同病种以外及未做镜检的自报者可计入相应预测终点阴性。AUC 的 P 检验 0.5。跨国 AUC 为描述性对照，无法等同为同一模型的外部验证。",
"7. BHQ090/080 的 1/2 表示过去一年总是/多数时候腹泻或便秘；BHQ060 的 6/7 与 1/2 为通常的稀便和硬便。分别列频率、粪形、两者同时满足及逐项频数；任一明确不满足即不符合复合定义。此定义衡量经常性症状，未验证连续病程。药品通过 RXDDRGID 合并 Multum 通用名和类别并汇总至人。IBD 相关 Rx 按指定成分，剔除明确鼻用/吸入等途径；甲氨蝶呤等存在其他适应证，未明途径的单方布地奈德计入。系统性抗菌药包括全身用抗菌类别和特定通用名，排除外用、滴眼、局部肠用利福昔明及尿路消毒药乌洛托品。记录不能确定实际适应证、剂量、疗程；药名无法识别且无明确目标药者保守记未知。",
"8. 2019 公共 LMF 使用 ELIGSTAT=1、MORTSTAT 及访谈至死亡/2019-12-31 的 PERMTH_INT/12；一个人对 Any IBD 仅贡献一次。表内是未加权实数和人年。稀疏事件只支持描述性随访。"))
section("设计样本 · Design domains",tab=res$Design)
prop_table <- function(tab) tab[,.(domain,group,variable,events,n,df_design,
     'Raw % [95% CI]'=ci(raw_pct,raw_lo,raw_hi,2),
     'Weighted % [95% CI]'=ci(weighted_pct,weighted_lo,weighted_hi,2),reliability)]
section("A1 患病率 · Prevalence",tab=prop_table(res$A_prevalence))
section("A2 结肠镜追问 · Colonoscopy at diagnosis among cases",tab=prop_table(res$A_colonoscopy))
section("A3 亚型患病率比 · UC/CD prevalence ratio",tab=res$A_subtype_ratio[,.(domain,group,method,denominator,
     uc_n,uc_denom,cd_n,cd_denom,dual_n,df_design,'PR [95% CI]'=ci(estimate,lower,upper),P=pv(p))])
blood <- copy(res$B_blood)
blood_format <- function(m,sd,q1,q3) ifelse(!is.na(sd),paste0(fmt(m,2)," ± ",fmt(sd,2)),
                                             paste0(fmt(m,2)," [",fmt(q1,2),", ",fmt(q3,2),"]"))
section("B1 化验分布 · Blood markers",tab=blood[,.(domain,group,variable,n,df_design,
  'Raw distribution'=blood_format(raw,raw_sd,raw_q1,raw_q3),'Raw limits'=paste(fmt(raw_lo,2),fmt(raw_hi,2),sep=" to "),
  'Weighted distribution'=blood_format(weighted,weighted_sd,weighted_q1,weighted_q3),
  'Weighted limits'=paste(fmt(weighted_lo,2),fmt(weighted_hi,2),sep=" to "))])
section("B2 高 CRP 与贫血 · High CRP and anemia",tab=prop_table(res$B_blood_percent))
or_tab <- function(t) t[,.(domain,variable,predictor,method,n,events,df_design,df_test,
                      'aOR [95% CI]'=ci(estimate,lower,upper),P=pv(p),converged,notes)]
section("B3 炎症极性 · Adjusted associations",tab=or_tab(res$B_adjusted_OR))
section("B4 与联合血检模型对照的 CD 系数 · Joint-panel CD association",tab=or_tab(res$B_joint_CD))
section("B5 折外区分度 · Five-fold discrimination",tab=res$B_AUC[,.(domain,group,n,events,df_design,
       fold_cases,'AUC [95% CI]'=ci(estimate,lower,upper),P=pv(p))])
section("B6 CHARLS 原表只读参照 · Locked CHARLS comparison",tab=res$CHARLS_reference[,.(origin,outcome,metric,n,cases,
       'Estimate [95% CI]'=ci(estimate,lower,upper),P=pv(p))])
section("C1 症状与处方 · Symptoms and past-month prescriptions",tab=prop_table(res$C_symptoms_Rx))
section("C2 调整比较 · Adjusted symptom and medication odds",tab=or_tab(res$C_adjusted_OR))
section("C3 题项逐码核验 · Item response frequencies",tab=prop_table(res$C_item_codes))
section("D 死亡随访 · Linked mortality through 2019",tab=res$D_mortality[,.(domain,group,case_n,n,excluded,events,person_months,
      person_years=fmt(person_years,3),df_design)])
section("来源与复现 · Sources and reproducibility",c(
"工作簿与同名单一 CSV 包含完整精度、设计与模型诊断、所用文件指纹、药物逐品种编码。每个工作表对应 CSV 的 sheet 字段。", 
"[ARQ_F codebook and weighting](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2009/DataFiles/ARQ_F.htm) · [BHQ_F codebook](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2009/DataFiles/BHQ_F.htm) · [NCHS survey reliability](https://wwwn.cdc.gov/nchs/nhanes/tutorials/reliabilityofestimates.aspx) · [NCHS public-use linked mortality](https://www.cdc.gov/nchs/data-linkage/mortality-public.htm)"),res$Software)
writeLines(enc2utf8(report),paste0(prefix,"_dossier.md"),useBytes=TRUE)
cat(paste(report,collapse="\n"),"\n",sep="")

