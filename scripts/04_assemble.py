"""汇总Rubin估计、共同样本方向分解、质控及可直接作图的汇总数据。"""
from pathlib import Path
from hashlib import sha256
import os,sys,shutil,tempfile,json
import numpy as np,pandas as pd
from scipy import stats
from openpyxl import load_workbook
from statsmodels.stats.multitest import multipletests
root=Path(__file__).resolve().parent.parent
work=Path(sys.argv[1]);target=root/'results';tables=target/'tables'
def read(k):return pd.read_csv(work/(k+'.csv'),low_memory=False)
def concat(pat):
    files=sorted(f for f in work.glob(pat) if not f.name.startswith('.'))
    return pd.concat([pd.read_csv(f,low_memory=False).assign(source=f.stem) for f in files],ignore_index=True)
def pool(data):
    rows=[]
    for keys,s in data.groupby(['model','term','year','outcome','method'],sort=True):
        assert len(s)==20 and s.source.nunique()==20 and s.n.nunique()==1 and s.events.nunique()==1,keys
        Q=s.beta.mean();U=(s.se**2).mean();B=s.beta.var();T=U+1.05*B;se=np.sqrt(T);df=19*(1+U/(1.05*B))**2 if B>1e-25 else np.inf
        crit=stats.t.ppf(.975,df)
        rr=dict(zip(['model','term','year','outcome','method'],keys))
        rr.update(m=20,n=s.n.iloc[0],events=s.events.iloc[0],beta=Q,se=se,estimate=np.exp(Q),lower=np.exp(Q-crit*se),upper=np.exp(Q+crit*se),
                  p=2*stats.t.sf(abs(Q/se),df),df=df,within_var=U,between_var=B,missing_variance_fraction=1.05*B/T,MCSE=np.sqrt(B/20))
        for column in ['group_n','group_events','ref_n','ref_events']:
            if column in s:
                assert s[column].nunique()==1,(keys,column)
                rr[column]=s[column].iloc[0]
        rows.append(rr)
    return pd.DataFrame(rows)
def ev(hr,rare):
    ratio=np.maximum(hr,1/hr)
    if not rare:ratio=(1-.5**np.sqrt(ratio))/(1-.5**np.sqrt(1/ratio))
    return ratio+np.sqrt(ratio*(ratio-1))
def collect():
    m=read('cohort');s=concat('scenario_*.csv');pa=pool(concat('fit_*.csv'));other=pool(concat('extra_*.csv'));allp=pd.concat([pa,other],ignore_index=True)
    st3=pd.read_csv(tables/'03_primary_effects.csv');cc=st3[st3.adjustment.eq(3)].rename(columns={'exposure':'measure_code'}).copy();cc['model']=cc.measure_code
    cc=pd.concat([cc,s[s.outcome.eq('nco')]],ignore_index=True);idx=['year','model','outcome','term','method']
    compare=pa[~pa.model.str.startswith('revision')].merge(cc[idx+['n','events','estimate','lower','upper','p']],on=idx,how='left',suffixes=('','_cca'),validate='1:1')
    assert compare.n_cca.notna().all() and (compare.n>=compare.n_cca).all()
    revisions=allp[allp.model.str.startswith('revision')].copy()
    shift=pool(concat('shift_*.csv'));shift['percent_change']=100*(shift.estimate-1);shift['percent_lower']=100*(shift.lower-1);shift['percent_upper']=100*(shift.upper-1)
    assert len(revisions.groupby(['year','outcome','method','term']).size().unique())==1
    k=['term','year','outcome','method'];partners=revisions[revisions.model=='revision_raw'][k+['estimate']].rename(columns={'estimate':'raw_HR'})
    revisions=revisions.merge(partners,on=k);revisions['pct_vs_raw']=100*(revisions.estimate/revisions.raw_HR-1)
    e=compare[compare.method.eq(np.where(compare.outcome=='death','cloglog','Weibull'))].copy()
    erows=[]
    for tag,sfx in [('CCA','_cca'),('MICE','')]:
        ed=e[idx].copy();ed['analysis']=tag
        for k in ['n','events','estimate','lower','upper','p']:ed[k]=e[k+sfx]
        limit=np.where((ed.lower<=1)&(ed.upper>=1),1,np.where(ed.estimate>=1,ed.lower,ed.upper))
        for nm,rare in [('common',False),('rare',True)]:
            ed['E_point_'+nm]=ev(ed.estimate,rare);ed['E_limit_'+nm]=ev(limit,rare)
        ed['closest_limit']=limit;erows.append(ed)
    evidence=pd.concat(erows,ignore_index=True)
    forest=concat('forest_*.csv');pairs=forest[['model','outcome','interaction_p']].drop_duplicates()
    assert len(pairs)==24
    pairs['interaction_BH_q']=multipletests(pairs.interaction_p,method='fdr_bh')[1];forest=forest.merge(pairs,on=['model','outcome','interaction_p'])
    tr=read('mi_trace');track=[];iterations=int(tr.iteration.max()); tail=iterations//2
    assert iterations in (30,60)
    for (y,k),s1 in tr.groupby(['year','variable']):
        mat=s1.pivot(index='seed',columns='iteration',values='mean').sort_index(axis=1).iloc[:,-tail:].to_numpy()
        assert mat.shape==(20,tail);W=np.mean(mat.var(axis=1,ddof=1));B=tail*mat.mean(axis=1).var(ddof=1)
        track.append(dict(year=y,variable=k,chains=20,last_iterations=tail,classical_Rhat=max(1,(((tail-1)*W+B)/(tail*W))**.5) if W>0 else np.nan,within_chain_variance=W))
    direct=[]
    for a,b in [(0,0),(0,1),(1,0),(1,1)]:
        zz=m[(m.gi_2011==a)&(m.r1digeste==b)]
        yy=zz[[f'gi_{j}' for j in (2013,2015,2018,2020,2021,2022,2023)]]
        direct.append(dict(raw=a,harmonized=b,n=len(zz),flag5=(zz.r1digestf==5).sum(),flag6=(zz.r1digestf==6).sum(),
            observed_later=yy.notna().any(axis=1).sum(),later_positive=yy.eq(1).any(axis=1).sum(),later_negative=yy.eq(0).any(axis=1).sum(),
            w2_gi_observed=zz.gi_2013.notna().sum(),w2_gi_yes=zz.gi_2013.eq(1).sum(),death_all=zz.death_event.sum(),death_by_w2=zz.death_ascertainment_year.le(2013).sum()))
    strobe=json.loads((root/'audit/strobe_flow_counts.json').read_text())
    meta=pd.DataFrame([dict(stage='all_wave_source',n=strobe['baseline'],positive_CRP11=strobe['crp_gt10_2011'],positive_CRP15=strobe['crp_gt10_2015'],cancer_unknown=strobe['cancer_unknown']),dict(stage='primary_no_known_cancer',n=len(m),positive_CRP11=m.flag_crp_gt10_2011.sum(),positive_CRP15=m.flag_crp_gt10_2015.sum(),cancer_unknown=m.flag_cancer_2011.isna().sum())])
    ref=s[s.model=='main_CCA'].merge(cc[(cc.model=='gi_pheno_main_2011')&(cc.year==2011)][['outcome','method','term','estimate']],on=['outcome','method','term'],suffixes=('','_prev'))
    assert len(ref)==12 and np.allclose(ref.estimate,ref.estimate_prev,rtol=1e-7)
    t={'flow':read('flow'),'missingness':read('missingness'),'missing_groups':read('missing_groups'),'mi_vs_CCA':compare,
       'mi_diagnostics':pd.DataFrame(track),'mi_distribution':read('mi_distribution'),'mi_trace':tr,
       'sensitivity_HR':s,'scenario_coefficients':concat('coef04_*.csv'),'component_contrasts':read('component_contrasts'),
       'exclusion_counts':meta,'FI_items':read('fi_rebuild'),'FI_incidence':read('fi_incident'),'FI_mixed_slopes':read('fi_slopes'),
       'NCO':compare[compare.outcome.eq('nco')],'E_values':evidence,'forest_subgroups':forest,'W6_prevalence':read('wave_summ'),
       'W6_OR':read('wave_coeff'),'W6_OOF_AUC':read('wave_au'),'W6_symptom_OR':read('wave_cross'),'W6_purification':read('wave_pure'),
       'W6_pure_blood':read('wave_lab'),'revision_MICE':revisions,'revision_shift':shift,'revision_counts':pd.DataFrame(direct)}
    manifest=pd.read_csv(root/'audit'/'fi_item_manifest.csv')
    manifest['full']=True
    manifest['no_cesd']=~manifest.item.str.startswith('cesd_')
    manifest['no_function']=~manifest.item.str.startswith(('adl_','iadl_'))
    manifest['neither']=manifest.no_cesd & manifest.no_function
    assert (manifest.groupby('year')[['full','no_cesd','no_function','neither']].sum().to_numpy()==[33,27,22,16]).all()
    t['FI_item_manifest']=manifest
    t['rare_covariate_stress']=pool(concat('sparsecheck_*.csv'))
    t['binary_GI_revision']=pool(concat('binaryfit_*.csv'))
    bs=pool(concat('binaryshift_*.csv'))
    for k,dest in [('estimate','percent_change'),('lower','percent_lower'),('upper','percent_upper')]:bs[dest]=100*(bs[k]-1)
    t['binary_GI_shift']=bs
    keys=['term','year','outcome','method']
    for effects in [shift,bs]:
        w=effects.pivot(index=keys,columns='model',values='beta')
        assert np.allclose(w['up_shapley']+w['down_shapley'],w['total'],rtol=1e-8,atol=1e-9)
    main_fi=t['FI_incidence'].query("model=='full'")
    orig=s[(s.model=='main_CCA')&(s.outcome=='frailty')].set_index('term').sort_index()
    assert np.allclose(main_fi.set_index('term').sort_index()[['n','events','estimate','lower','upper']],orig[['n','events','estimate','lower','upper']])
    assert len(t['forest_subgroups'])==96 and t['mi_vs_CCA'].m.eq(20).all()
    assert t['mi_distribution'].groupby(['year','variable']).seed.nunique().eq(20).all()
    assert t['mi_trace'].groupby(['year','variable','seed']).iteration.nunique().eq(iterations).all()
    if (work/'mi_logged.csv').exists():t['mi_logged']=read('mi_logged')
    fitlog=pd.concat([concat('fit_*.csv'),concat('extra_*.csv')],ignore_index=True)
    fitlog['chain_seed']=fitlog.source.str.rsplit('_',n=1).str[-1].astype(int)
    t['mi_fit_diagnostics']=fitlog[['year','model','outcome','method','chain_seed','n','events','iterations','warning']].drop_duplicates()
    assert t['mi_fit_diagnostics'].groupby(['year','model','outcome','method']).chain_seed.nunique().eq(20).all()
    reproducible=[*(root/'data_derived').glob('charls_gi_inflamm_*.parquet'),root/'results/03_statistical_report.md',tables/'03_primary_effects.csv',root/'audit/fi_item_manifest.csv',root/'audit/strobe_flow_counts.json']
    reproducible.extend(f for pattern in ['04_*.R','04_*.py','03_survival_models.R','03_wave6.R','03_model_io.py','02b_build_master_cohort.py'] for f in (root/'scripts').glob(pattern))
    t['provenance']=pd.DataFrame([dict(project_relative_path=str(f.relative_to(root)),bytes=f.stat().st_size,sha256=sha256(f.read_bytes()).hexdigest()) for f in sorted(set(reproducible))])
    for f in t.values():
        if 'source' in f:f.drop(columns='source',inplace=True)
    return t
def write(t,report):
    dest=work/'publication';dest.mkdir(exist_ok=True);xlsx=dest/'04_sensitivity_audit.xlsx'
    with pd.ExcelWriter(xlsx,engine='xlsxwriter',engine_kwargs={'options':{'strings_to_formulas':False,'strings_to_urls':False}}) as xl:
        for key,df in t.items():
            assert len(df)>0
            df.to_csv(dest/('04_'+key+'.csv'),index=False);df.to_excel(xl,sheet_name=key,index=False)
            sh=xl.sheets[key];sh.autofilter(0,0,len(df),len(df.columns)-1);sh.freeze_panes(1,2)
            for i,k in enumerate(df):sh.set_column(i,i,max(13,len(k)+2,28 if k in ['model','term','variable','scope','outcome'] else 0))
    wb=load_workbook(xlsx,read_only=True,data_only=True)
    assert wb.sheetnames==list(t)
    for name,df in t.items():
        ws=wb[name];assert (ws.max_row,ws.max_column)==(len(df)+1,len(df.columns))
        back=pd.read_csv(dest/('04_'+name+'.csv'));assert back.shape==df.shape
        # Verify persisted Excel values against each CSV, allowing spreadsheet numeric precision.
        excel=pd.DataFrame(ws.values)
        assert list(excel.iloc[0])==list(back.columns)
        excel=excel.iloc[1:].reset_index(drop=True);excel.columns=back.columns
        for col in back:
            if pd.api.types.is_numeric_dtype(back[col]) and not pd.api.types.is_bool_dtype(back[col]):
                assert np.allclose(pd.to_numeric(excel[col]),back[col],atol=1e-12,rtol=1e-11,equal_nan=True),(name,col)
            else:
                assert excel[col].fillna('').astype(str).equals(back[col].fillna('').astype(str)),(name,col)
        assert not {'ID','pid','householdID','communityID','person'} & set(back.columns),name
    wb.close();(dest/'04_robustness_report.md').write_text(report,encoding='utf8')
    for f in sorted(dest.iterdir()):
        dst=(target if f.suffix=='.md' else tables)/f.name
        expected=sha256(f.read_bytes()).digest()
        with tempfile.NamedTemporaryFile(dir=dst.parent,delete=False) as o:
            with f.open('rb') as src:shutil.copyfileobj(src,o)
            o.flush();os.fsync(o.fileno());tmp=Path(o.name)
        assert sha256(tmp.read_bytes()).digest()==expected
        os.replace(tmp,dst)
    for f in dest.iterdir():
        dst=(target if f.suffix=='.md' else tables)/f.name
        assert sha256(dst.read_bytes()).digest()==sha256(f.read_bytes()).digest(),dst
if __name__=='__main__':
    import importlib
    t=collect();write(t,importlib.import_module('04_report').render(t,read('cohort')))

