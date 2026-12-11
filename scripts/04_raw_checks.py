import os, sys
"""只读源问卷，按上一步条目定义逐波重构FI，解码医保、医疗利用、Wave 6同访谈GI。"""
import sys,subprocess,importlib,io
from pathlib import Path
import numpy as np,pandas as pd
c=importlib.import_module('02b_build_master_cohort');a=c.a;b=c.b
def main(work):
    d=pd.read_csv(work/'cohort.csv',low_memory=False).set_index('pid')
    py=os.environ.get("CHARLS_MODEL_PYTHON",sys.executable)
    out=subprocess.check_output([py,"-c","import sys,pandas as pd;d=pd.read_parquet(sys.argv[1],columns=['ID','flag_main_analysis']);print(d.loc[d.flag_main_analysis,'ID'].to_csv(index=False),end='')",str(b.PROJECT/'data_derived/charls_gi_inflamm_master.parquet')])
    ids=pd.read_csv(io.BytesIO(out),dtype=str).ID
    assert ids.is_unique and len(ids)==len(d) and (d.index==np.arange(1,len(d)+1)).all()
    idx=pd.Index(ids,name='ID');pid=pd.Series(d.index,index=idx);d.index=idx
    f=b.DEM11.with_name('health_care_and_insurance.dta')
    keys=[f'ea001s{i}' for i in range(1,11)]
    raw=a.data(f,keys+['ed001','ee003']).reindex(idx)
    yes=pd.DataFrame({k:raw[k].eq(j) for j,k in enumerate(keys,1)});n=yes.sum(axis=1)
    ins=pd.Series(pd.NA,index=idx,dtype='string')
    for group,nums in [('urban_employee',[1]),('rural_coop',[3]),('resident',[2,4]),('public_aid_other',[5,6,7,8,9]),('uninsured',[10])]:
        ins.loc[yes[[keys[i-1] for i in nums]].any(axis=1)&n.eq(1)]=group
    ins.loc[n.gt(1)&~yes[keys[-1]]]='multiple'
    access=pd.DataFrame({'pid':pid,'insurance':ins,'outpatient':raw.ed001.map({1:1,2:0}),'inpatient':raw.ee003.map({1:1,2:0})})
    access.to_csv(work/'access.csv',index=False)
    curves=[];diagn=[];scores={};cal={}
    for y in c.Y:
        h=b.HEALTH[y];cog=h if y<=2015 or y==2020 else h.with_name('Cognition.dta' if y==2018 else 'Cognition_Depression.dta')
        start=9 if y<=2018 else 16 if y==2020 else 51
        ces=[f'dc{i:03}' for i in range(start,start+10)]
        orient=['dc002','dc003'] if y<=2015 else ['dc005_w4','dc002_w4'] if y==2018 else ['dc112','dc110'] if y>=2022 else ['dc004','dc002']
        q=a.data(cog,ces+orient).reindex(idx)
        parts={};grp={}
        def add(key,s,g):parts[key]=s;grp[key]=g
        for k in c.disease_names:
            if k!='gi':add(k,d[f'{k}_{y}'],'chronic')
        for i in [0,2,3,6,8,9]:add(ces[i],(c.sane(q,ces[i],[1,2,3,4])-1)/3,'cesd')
        for nm in orient:
            levels=b.meta(cog).variable_value_labels[nm];err=next(v for v,label in levels.items() if any(w in label.lower() for w in ['incorrect','not ok','error']))
            add(nm,c.col(q,nm).map({1:0,err:1}),'cognition')
        fn=list(range(10,21)) if y<=2018 else [1,3,5,7,9,11,12,14,16,22,20]
        db=[f'db{k:03}' for k in fn];sc=[f'db{k:03}' for k in [1,4,5,6,7,8,9]] if y<=2018 else []
        sr='da002' if y<=2018 else 'da001';hh=a.data(h,list(dict.fromkeys(db+sc+[sr]+(['da001'] if y<=2015 else []))),user_missing=True).reindex(idx)
        health=c.threshold(c.sane(hh,sr,range(1,6)),3)
        if y<=2015:health=health.combine_first(c.threshold(c.sane(hh,'da001',range(1,6)),4))
        add(sr,health,'selfhealth')
        for i,k in enumerate(db):
            fct=c.threshold(c.sane(hh,k,[1,2,3,4]),2)
            if y<=2018 and i<6:fct=fct.mask(hh[sc].eq(1).all(axis=1)&hh[k].isna(),0)
            add(k,fct,'function')
        mat=pd.DataFrame(parts,index=idx).astype('Float64')
        assert mat.shape[1]==33
        cal[y]=(d[f'visit_lower_{y}'],d[f'visit_upper_{y}'])
        for nm,remove in [('full',[]),('no_cesd',['cesd']),('no_function',['function']),('neither',['function','cesd'])]:
            use=[k for k in mat if grp[k] not in remove];ss=mat[use];fi=ss.mean(axis=1).where(ss.count(axis=1)>.8*len(use))
            if nm=='full':
                ref=d[f'frailty_index_{y}']
                assert np.array_equal(ref.isna(),fi.isna()) and np.allclose(ref.dropna(),fi.dropna().astype(float))
            scores.setdefault(nm,{})[y]=c.threshold(fi,.25)
            curves.append(pd.DataFrame({'pid':pid,'variant':nm,'year':y,'time':cal[y][0]-d.visit_lower_2011,'FI':fi}).dropna())
            diagn.append([nm,y,len(use),int(fi.count()),int((fi>=.25).sum())])
    events=pd.DataFrame({'pid':pid})
    for nm,vals in scores.items():
        inc=c.incident(vals,cal,d,2011)
        for k in ['baseline_prevalent','t_left','t_right','event','first_year']:events[f'inc_{nm}_{k}']=inc[k]
    events.to_csv(work/'fi_events.csv',index=False)
    pd.concat(curves).to_csv(work/'fi_long.csv',index=False)
    pd.DataFrame(diagn,columns=['variant','year','items','valid','positive']).to_csv(work/'fi_rebuild.csv',index=False)
    rv=[]
    for y,z in a.wave6()[1].items():
        rv.append(pd.DataFrame({'pid':pid,'year':y,'ibd_diag':z.any_ibd_diag.reindex(idx).astype('Int8'),'same_gi':z.gi.reindex(idx).astype('Int8')}))
    pd.concat(rv).to_csv(work/'w6_diag.csv',index=False)
if __name__=='__main__':main(Path(sys.argv[1]))

