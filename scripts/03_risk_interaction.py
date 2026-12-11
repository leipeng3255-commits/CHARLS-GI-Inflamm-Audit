"""Standardized 12-year risk interactions with IPCW and participant bootstrap."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np,pandas as pd,sys
from scipy.special import expit
from scipy.stats import norm
from threadpoolctl import threadpool_limits

def run(job):
    k,horizon,work=job
    with threadpool_limits(limits=1):
        return estimate(k,horizon,work)
def estimate(k,horizon,work):
    m=pd.read_csv(work/'cohort.csv',low_memory=False)
    g=m.four_2011;entry=m.visit_lower_2011
    if k=='death':
        kind=m.death_event;t=m.death_t_right.where(kind.eq(1),m.death_t_left)-entry
    else:
        e=m['inc_'+k+'_event'];kind=e.mask(e.eq(0)&m.death_event.eq(1),2)
        t=m['inc_'+k+'_t_left'].mask(e.eq(1),m['inc_'+k+'_t_right']).mask(kind.eq(2),m.death_t_right)-entry
    a=pd.DataFrame({'time':t,'kind':kind,'group':g,'age':(m.age_2011-60)/10,'female':m.sex_2011-1})
    for name in ['rural','drank_last_year','log_consumption_pc','bmi_screened','hypertension','diabetes','dyslipidemia','heart','stroke','lung','liver','kidney','arthritis','asthma','memory']:
        if k=='cvd' and name in ('heart','stroke'):continue
        a[name]=m[name+'_2011']
    for name,vv in [('smoking_status',[1,2]),('education_harmonized',[2,3]),('marital',[1]),('hukou',[1])]:
        z=m[name+'_2011']
        for v in vv:
            q=(z.isin([1,3]) if name=='marital' else z.eq(v));a[name+str(v)]=q.astype(float).where(z.notna())
    a=a[(m.death_time_conflict==0)&(t>=0)].dropna()
    g=a.group.to_numpy(int);t=a.time.to_numpy();kind=a.kind.to_numpy();N=len(a)
    X=np.column_stack([np.ones(N),*(g==i for i in [1,2,3]),a.drop(columns=['group','time','kind']).to_numpy(float)])
    known=(kind!=0)|(t>=horizon);Y=((kind==1)&(t<=horizon)).astype(float)
    # Weak ridge on nuisance coefficients only; leave intercept and the three exposure contrasts unpenalized.
    penalty=np.r_[np.zeros(4),np.full(X.shape[1]-4,0.25)]
    strata=[]
    for j in range(4):
        ix=np.flatnonzero(g==j);u,idx=np.unique(np.minimum(t[ix],horizon).round(7),return_inverse=True)
        strata.append((ix,idx,len(u)))
    def model(freq,b0=None):
        w=np.zeros(N);gmin=1.
        for ix,idx,u in strata:
            f=freq[ix];nr=np.cumsum(np.bincount(idx,weights=f,minlength=u)[::-1])[::-1]
            nC=np.bincount(idx,weights=f*((kind[ix]==0)&(t[ix]<horizon)),minlength=u)
            G=np.r_[1,np.cumprod(1-np.divide(nC,nr,out=np.zeros(u),where=nr>0))[:-1]]
            if G[-1]<1e-9:raise ValueError('Censoring positivity')
            gmin=min(gmin,G[-1]);w[ix]=known[ix]*f/G[idx]
        b=np.zeros(X.shape[1]) if b0 is None else b0.copy()
        for itr in range(45):
            mu=expit(X@b);h=(X.T*(mu*(1-mu)*w))@X;s=X.T@(w*(Y-mu))-penalty*b;h.flat[::h.shape[0]+1]+=penalty
            step=np.linalg.solve(h,s);b+=step/max(1,np.max(np.abs(step))/4)
            if np.max(np.abs(step))<1e-6:break
        else:raise ValueError('IRLS did not converge')
        eta=X@b-X[:,1:4]@b[1:4];risk=np.array([freq@expit(eta+x)/freq.sum() for x in [0,*b[1:4]]])
        r0,r1,r2,r3=risk;dif=r3-r1-r2+r0
        return np.r_[risk,dif,dif/r0,dif/r3,(r3-r0)/(r1+r2-2*r0)],b,gmin,itr+1
    point,b,gmin,it=model(np.ones(N));rng=np.random.default_rng(10991+sum(map(ord,k)))
    draws=[];coef=[];attempt=0
    while len(draws)<500 and attempt<650:
        attempt+=1
        try:v,bb,_,_=model(np.bincount(rng.integers(0,N,N),minlength=N),b)
        except (ValueError,np.linalg.LinAlgError):continue
        draws.append(v);coef.append(bb)
    if len(draws)!=500:raise RuntimeError('Insufficient bootstrap fits')
    def form(names,pts,dist,isrisk):
        lo,hi=np.percentile(dist,[2.5,97.5],axis=0);se=np.std(dist,axis=0,ddof=1)
        return [dict(outcome=k,term=key,estimate=x,lower=l,upper=h,se=s,p=2*norm.sf(abs((x-(1 if isrisk and key=='S' else 0))/s)),
          n=N,events=Y.sum(),horizon=horizon,boot_success=len(draws),attempts=attempt,min_G=gmin,iterations=it,nuisance_ridge=0.25) for key,x,l,h,s in zip(names,pts,lo,hi,se)]
    return form(['risk_G0','risk_G1','risk_G2','risk_G3','risk_interaction_RD','RERI','AP','S'],point,draws,True),form(['intercept','G1','G2','G3',*a.drop(columns=['group','time','kind']).columns],b,coef,False)
if __name__=='__main__':
    work=Path(sys.argv[1]);allr=[];allc=[]
    with ProcessPoolExecutor(max_workers=4) as ex:
        for r,c in ex.map(run,[(k,h,work) for h in [12.,10.] for k in ['death','frailty','adl','iadl','depression','cvd']]):allr+=r;allc+=c
    pd.DataFrame(allr).to_csv(work/'risk_interaction.csv',index=False);pd.DataFrame(allc).to_csv(work/'risk_logit_coefficients.csv',index=False)

