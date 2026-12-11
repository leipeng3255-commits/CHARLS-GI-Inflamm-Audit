"""Local Parquet and Stata input bridge. No edits to source or cohort files."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
from importlib.metadata import version, PackageNotFoundError

ROOT=Path(__file__).resolve().parent.parent

def prepare(work):
    dr=ROOT/'data_derived'; staged=ROOT/'raw_staged'
    def parquet(k):return pd.read_parquet(dr/f'charls_gi_inflamm_{k}.parquet')
    d=parquet('master'); panel=parquet('survival_panel')
    long=pd.read_parquet(dr/'charls_gi_inflamm_long.parquet',columns=['ID','year','gi'])
    assert d.ID.is_unique and not panel.duplicated(['ID','wave']).any() and not long.duplicated(['ID','year']).any()
    hist=long.loc[long.year<=2020].pivot(index='ID',columns='year',values='gi')
    hist_pos=hist.eq(1).sum(axis=1);valid=hist.count(axis=1)
    # Two observed positives establish repeated disease. Negative means <2 across observed visits (>=2 usable).
    d['multi_gi']=d.ID.map((hist_pos>=2).astype('Int8').where(valid>=2))
    hd=pd.read_stata(staged/'harmonized/H_CHARLS_D_Data.dta',columns=['ID','communityID','r1digeste','r1digestf'],convert_categoricals=False)
    assert hd.ID.is_unique
    d=d.merge(hd,on='ID',how='left',validate='1:1');assert d.ID.is_unique
    d=d.loc[d.flag_main_analysis].copy();assert len(d)==11304 and d.flag_paired_blood.sum()==7352
    d['pid']=np.arange(1,len(d)+1)
    for y in (2011,2015):
        gi=d[f'gi_{y}'];axis=d[f'high_crp_{y}']|d[f'anemia_{y}']
        d[f'axis_{y}']=axis
        d[f'four_{y}']=2*gi+axis.astype('Float64')
    axis=d.axis_2011;h=d.r1digeste
    d['harm_pheno']=np.where(h==0,0,np.where((h==1)&axis.fillna(False),2,np.where((h==1)&(~axis).fillna(False),1,np.nan)))
    d['cummean_phr']=(d.phr_2011+d.phr_2015)/2;d['cummean_tyg']=(d.tyg_2011+d.tyg_2015)/2
    pid=d.set_index('ID').pid
    panel['pid']=panel.ID.map(pid);panel=panel.dropna(subset=['pid']).drop(columns='ID')
    visits=[];allvis=[]
    for y in (2021,2022,2023):
        keys=['ID','da132','qu012','proxy']+[f'qu011_s{i}' for i in [1,2,3,4,5,6]]
        f=staged/f'2021_2023_wave6/CHARLS-W6-{y}/Health_Status_and_Functioning.dta'
        v=pd.read_stata(f,columns=keys,convert_categoricals=False)
        assert v.ID.is_unique
        out=pd.DataFrame({'pid':v.ID.map(pid),'year':y})
        for i,k in enumerate(['constipation','diarrhea','indigestion','cd','uc','gastritis'],1):
            z=v[f'qu011_s{i}'];assert set(z.dropna().unique())<={0,i}
            out[k]=z.eq(i).astype(float).where(z.notna())
        out['any_ibd']=out[['cd','uc']].max(axis=1,skipna=False)
        out['antibiotic']=v.qu012.map({1:1,2:0});out['malnutrition']=v.da132.map({1:1,3:0})
        out['nutrition_unsure']=v.da132.eq(2).where(v.da132.isin([1,2,3]))
        out['proxy']=v.proxy;visits.append(out.dropna(subset=['pid']))
        allvis.append(out.assign(person=v.ID))
    allvis=pd.concat(allvis,ignore_index=True);rawrows=[]
    for group in ['uc','cd','any_ibd']:
        pos=allvis[allvis[group].eq(1)]
        for k in ['constipation','diarrhea','indigestion','gastritis','antibiotic','malnutrition']:
            z=pos.groupby('person')[k].max()
            rawrows.append(dict(scope='all_wave6_source_audit',group=group,symptom=k,unique_people=len(z),valid=z.count(),hits=z.sum(),percent=100*z.mean()))
    assert rawrows[-1]['unique_people']==417
    pd.DataFrame(rawrows).to_csv(work/'w6_source_audit.csv',index=False)
    for frame,filename in [(d.drop(columns='ID'),'cohort'),(panel,'panel'),(pd.concat(visits),'visits')]:
        for k in frame.select_dtypes('bool').columns:frame[k]=frame[k].astype('Int8')
        frame.to_csv(work/(filename+'.csv'),index=False)
    env=[]
    for k in ['pyarrow','lifelines','statsmodels','scipy','scikit-learn','openpyxl']:
        try:v=version(k)
        except PackageNotFoundError:v='missing'
        env.append(['Python',k,v])
    pd.DataFrame(env,columns=['runtime','package','version']).to_csv(work/'python_environment.csv',index=False)
if __name__=='__main__':prepare(Path(sys.argv[1]))

