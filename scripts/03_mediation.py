"""Participant bootstrap for additive longitudinal path models on 8-year risks."""
from pathlib import Path
import sys,os
import numpy as np
import pandas as pd
from scipy.stats import norm
from concurrent.futures import ProcessPoolExecutor
from threadpoolctl import threadpool_limits

def study(task):
    path,outcome,horizon,work=task
    m=pd.read_csv(work/'cohort.csv',low_memory=False)
    m=m[m.flag_paired_blood.eq(1)].copy()
    if path=='A_famine':
        m=m[m.birth_year_lh_link.between(1942,1962)].copy()
    entry=m.visit_lower_2015
    death=m.death_event.eq(1)
    if outcome=='death':
        tm=np.where(death,m.death_t_right,m.death_t_left)-entry
        kind=death.astype(int)
    else:
        p='lm_inc_'+outcome+'_'
        event=m[p+'event'];valid=event.notna()
        competing=event.eq(0)&death
        tm=np.where(event.eq(1),m[p+'t_right'],np.where(competing,m.death_t_right,m[p+'t_left']))-entry
        tm=tm.where(valid)
        kind=event.fillna(0).astype(int)+2*competing.astype(int)
    d=pd.DataFrame({'time':tm,'kind':kind},index=m.index)
    d['age10']=(m.age_2011-60)/10;d['female']=m.sex_2011-1
    C=['age10','female'];E=[];M1=[];M2=[]
    if path in ('A','A_famine'):
        m['early_poor_health']=m.child_health_hs002.ge(4).where(m.child_health_hs002.notna())
        m['sanitation_any']=m.child_sanitation_score.ge(1).where(m.child_sanitation_score.notna())
        E=['child_food_shortage','family_starvation','early_poor_health','private_toilet_before15','sanitation_any']
        if path=='A_famine':E=['family_starvation']
        for y,ms in [(2011,M1),(2015,M2)]:
            g=m[f'four_{y}']
            for i in (1,2,3):
                k=f'state{i}_{y}';d[k]=g.eq(i).astype(float).where(g.notna());ms.append(k)
        for k in E:d[k]=m[k].astype(float)
    else:
        for k in ['rural','drank_last_year','bmi_screened','log_consumption_pc','hypertension','diabetes','dyslipidemia','heart','stroke','lung','liver','kidney','arthritis','asthma','memory']:
            d[k]=m[k+'_2011'];C.append(k)
        for k,levels in [('smoking_status',[1,2]),('education_harmonized',[2,3]),('hukou',[2]),('marital',[1])]:
            z=m[k+'_2011']
            for v in levels:
                name=f'{k}_{v}';d[name]=(z.isin([1,3]) if k=='marital' else z.eq(v) if k!='hukou' else z.ne(1)).astype(float).where(z.notna());C.append(name)
        for i in [1,2]:
            k='phenotype_'+str(i);s=m.gi_pheno_main_2011;d[k]=s.eq(i).astype(float).where(s.notna());E.append(k)
        M1=['log_crp_2015','anemia_2015','depression_2015']
        for k in M1:d[k]=m[k]
    d=d.loc[m.death_time_conflict.eq(0)&d.time.ge(0)].dropna().copy()
    t=d.time.to_numpy();kind=d.kind.to_numpy();N=len(d);X=d[E+C].to_numpy(float)
    X=np.column_stack([np.ones(N),X]);names=['intercept']+E+C
    M=d[M1].to_numpy(float);X1=np.column_stack([X,M]);n0=X.shape[1];n1=len(M1)
    nextM=d[M2].to_numpy(float);full=np.column_stack([X1,nextM])
    # P(T_cens>=t) from product-limit immediately before each observed time.
    times,ii=np.unique(np.minimum(t,horizon),return_inverse=True);u=len(times)
    early=t<horizon-1e-9; censored=early&(kind==0);known=~censored
    target=((t<=horizon)&(kind==1)).astype(float)
    def regress(x,y,w):
        wx=x.T*w
        gram=wx@x;rhs=wx@y
        try:return np.linalg.solve(gram,rhs)
        except np.linalg.LinAlgError:return np.linalg.lstsq(gram,rhs,rcond=1e-12)[0]
    def estimate(freq,details=False):
        count=np.bincount(ii,weights=freq,minlength=u);at=np.cumsum(count[::-1])[::-1]
        loses=np.bincount(ii,weights=freq*censored,minlength=u)
        G=np.r_[1,np.cumprod(1-np.divide(loses,at,out=np.zeros(u),where=at>0))[:-1]]
        if G[-1]<=0:raise ValueError('no censoring support at horizon')
        w=freq*known/G[ii]
        b=regress(X,M,freq)
        q=regress(X1,nextM,freq) if M2 else np.empty((X1.shape[1],0))
        r=regress(full,target,w)
        allrows=[];labels=[]
        for j,e in enumerate(E,1):
            direct=r[j]
            effects=b[j,:]*r[n0:n0+n1]
            if M2:
                effects=np.r_[effects,q[j,:]*r[n0+n1:],(b[j,:]@q[n0:,:])*r[n0+n1:]]
                labs=['via_'+k for k in M1]+['via_'+k+'_only' for k in M2]+['via_2011_then_'+k for k in M2]
            else:labs=['via_'+k for k in M1]
            indirect=effects.sum();total=direct+indirect
            for k,v in zip(['direct_RD','total_RD','joint_indirect_RD']+labs,[direct,total,indirect,*effects]):
                labels.append((e,k));allrows.append(v)
            for k,v in zip(['joint_mediated_pct']+[k+'_pct' for k in labs],[indirect,*effects]):
                labels.append((e,k));allrows.append(v*100/total if abs(total)>1e-12 else np.nan)
        vals=np.r_[allrows,b.T.ravel(),q.T.ravel(),r]
        if not details:return vals
        coef_names=[(k,n) for k in M1 for n in names]+[(k,n) for k in M2 for n in names+M1]+[('outcome',n) for n in names+M1+M2]
        pred=full@r
        return vals,labels,coef_names,G[-1],np.mean((pred<0)|(pred>1)),np.linalg.cond(full.T@(w[:,None]*full))
    point,labs,coefs,lastG,outside,cond=estimate(np.ones(N),True)
    rng=np.random.default_rng(20261210+['death','frailty','depression','adl','iadl','cvd'].index(outcome)+100*(path=='B'))
    draws=np.full((1000,len(point)),np.nan);fail=0
    i=0;attempt=0
    while i<1000 and attempt<1100:
        attempt+=1
        freq=np.bincount(rng.integers(0,N,size=N),minlength=N)
        try:
            draws[i]=estimate(freq);i+=1
        except (np.linalg.LinAlgError,ValueError):fail+=1
    if i!=1000:raise RuntimeError("Insufficient full-rank bootstrap draws")
    lower,upper=np.nanpercentile(draws,[2.5,97.5],axis=0);se=np.nanstd(draws,axis=0,ddof=1)
    pval=2*norm.sf(np.abs(np.divide(point,se,out=np.full_like(point,np.nan),where=se>0)))
    rows=[];cs=[]
    for i,(v,k) in enumerate(labs+coefs):
        row=dict(path=path,outcome=outcome,variable=v,term=k,estimate=point[i],lower=lower[i],upper=upper[i],p=pval[i],bootstrap_se=se[i],
            n=N,horizon_years=horizon,events=int(target.sum()),boot_success=int(np.isfinite(draws[:,i]).sum()),resamples=1000,attempts=attempt,KM_G_horizon=lastG,
            risk_predictions_outside_unit=outside,condition_number=cond)
        (rows if i<len(labs) else cs).append(row)
    return rows,cs

def run_task(task):
    with threadpool_limits(limits=1):return study(task)
if __name__=='__main__':
    work=Path(sys.argv[1]);rows=[];cs=[]
    tasks=[(p,k,h,work) for h in [8.,6.] for p in ['A','A_famine','B'] for k in (['death','frailty','depression','adl','iadl','cvd'] if p=='A' else ['death','frailty'])]
    with ProcessPoolExecutor(max_workers=4) as ex:
        for a,b in ex.map(run_task,tasks):rows+=a;cs+=b
    pd.DataFrame(rows).to_csv(work/'mediation.csv',index=False)
    pd.DataFrame(cs).to_csv(work/'mediation_coefficients.csv',index=False)

