import os, sys
"""B. 构建 CHARLS 前瞻队列、区间结局及离散时间风险面板。"""
import importlib
import json
import os
import subprocess
import re
import tempfile
from pathlib import Path
import pandas as pd
import numpy as np

a=importlib.import_module('02a_audit_qu011_and_harmonized_diff')
b=a.b
Y=a.Y
W={2011:1,2013:2,2015:3,2018:4,2020:5,2021:6,2022:6,2023:6}
A=b.AUDIT
OUT=b.PROJECT/'data_derived'
disease_names=['hypertension','dyslipidemia','diabetes','cancer','lung','liver','heart','stroke','kidney','gi','psych','memory','arthritis','asthma']
ADL=['dress','bathe','eat','transfer','toilet','continence']
IADL=['chores','cook','shop','money','meds']
FI_LIST=[]
NCO_CAND=['hip_fracture','fall','vision_far_poor','vision_near_poor','hearing_poor','cataract_surgery']
def n(s):
    return pd.to_numeric(s,errors='coerce').astype('Float64')
def boolnum(s):
    return s.astype('Float64')
def logical_any(cols):
    m=pd.concat(cols,axis=1).astype('Float64')
    return m.max(axis=1).where(m.eq(1).any(axis=1)|m.notna().all(axis=1)).astype('Float64')
def threshold(s,x):
    return s.ge(x).astype('Float64').where(s.notna())
def col(d,c):
    return n(d[c]) if c in d else pd.Series(pd.NA,index=d.index,dtype='Float64')
def sane(d,c,allowed):
    s=col(d,c);return s.where(s.isin(allowed))
def public_name(d,suffix):
    return d.rename(columns=lambda k:f'{k}_{suffix}')
def unique(d):
    df=d.reset_index()
    assert df['ID'].is_unique
    return d

def annual_health(y):
    f=b.HEALTH[y]; names=b.meta(f).column_names
    # 只读所需变量，避免无关字符串、开放文本和自由填写的地址进入队列。
    prefixes=('da007_','da010_w2_2_','zda007_','da002_','da003_','da011_','da012_','da010_10_')
    exact={'da001','da002','da049','da033','da034','da039','da057','da058','da065','da035','da035_w2_1','da035_w2_2','zcataract','zda035','da059','da062',
           'da023','da023_w4','da022','da025','da025_w4','da026','da040','da041','da043','da044'}
    exact.update(f'db{i:03}' for i in range(1,24))
    d=a.data(f,[c for c in names if c in exact or c.startswith(prefixes)])
    cog=f if y<=2015 or y==2020 else f.with_name('Cognition.dta' if y==2018 else 'Cognition_Depression.dta')
    if cog!=f:d=d.reindex(d.index.union(a.data(cog).index,sort=False))
    o=pd.DataFrame(index=d.index);items={};maps={}
    def deficit(key,s,source,rule):
        items[key]=s
        maps[key]=(str(source),rule)
    def disease(k):
        direct=(f'da007_{k}_' if y<=2018 else f'da003_{k}_' if y==2020 else f'da011_{k}_')
        assert direct in d
        v=col(d,direct).map({1:1,2:0}).astype('Float64')
        if y==2011:return v,direct
        cmp=(f'da010_w2_2_{k}_' if y<=2018 else f'da002_{k}_' if y==2020 else f'da012_{k}_')
        route=col(d,cmp)
        extra=pd.Series(pd.NA,index=d.index,dtype='Float64')
        extra.loc[route.isin([1,2,3])]=1
        if y==2018:extra.loc[route.eq(99)]=0
        if y in (2013,2015):
            z=col(d,f'zda007_{k}_'); verify=col(d,f'da007_w2_1_{k}_')
            extra.loc[(z.eq(1)&verify.eq(1))|(z.eq(2)&verify.eq(2))]=1
            nxt=col(d,f'da007_w2_2_{k}_').map({1:1,2:0}).astype('Float64')
            extra=nxt.combine_first(extra)
            cmp+=f';zda007_{k}_;da007_w2_1_{k}_;da007_w2_2_{k}_'
        return v.combine_first(extra),direct+';'+cmp
    for j,name in enumerate(disease_names,1):
        k=j+(2 if y>=2021 else 1 if y==2020 else 0) if j>=13 else j
        val,src=disease(k)
        if name=='memory' and y>=2021:
            other,s2=disease(13);val=logical_any([val,other]);src+=';'+s2
        o[name]=val
        if name!='gi':deficit('dx_'+name,val,src,'医生诊断=1；本波明确否=0；依问卷核实分支，不回填既往')
    original=b.grade_gi(y).reindex(o.index)
    assert o.gi.fillna(-1).eq(original.fillna(-1)).all()
    o['cvd']=logical_any([o.heart,o.stroke])
    adcodes=range(10,16) if y<=2018 else [1,3,5,7,9,11]
    icodes=[16,17,18,19,20] if y<=2018 else [12,14,16,22,20]
    # 2011–2018官方衔接代码按七项活动能力全无困难识别整段ADL的计划跳问。
    screen=[f'db{k:03}' for k in [1,4,5,6,7,8,9]]
    if y<=2018:
        routed=d[screen].eq(1).all(axis=1)
        tagged=a.data(f,[f'db{k:03}' for k in adcodes],user_missing=True).reindex(o.index)
    def function_items(labels,nums,group):
        vs=[]
        for lab,k in zip(labels,nums,strict=True):
            c=f'db{k:03}';s=threshold(sane(d,c,[1,2,3,4]),2)
            source=c;rule='有任何困难(2–4)=1；无困难(1)=0'
            if group=='adl' and y<=2018:
                s=s.mask(routed&tagged[c].isna(),0)
                source+=';'+','.join(screen);rule+='；七项筛查全1且本条系统缺失时依访谈路由记0，拒答等保留'
            vs.append(s)
            if lab!='phone':deficit(group+'_'+lab,s,source,rule)
        return vs
    av=function_items(ADL,adcodes,'adl');iv=function_items(IADL,icodes,'iadl')
    if y<=2018:o['adl_routed_negative']=routed&tagged.isna().all(axis=1)
    o['adl']=logical_any(av);o['iadl_common5']=logical_any(iv)
    if y>=2020:iv+=function_items(['phone'],[18],'iadl')
    o['iadl']=logical_any(iv)
    o['adl_n_valid']=pd.concat(av,axis=1).count(axis=1)
    o['iadl_n_valid']=pd.concat(iv,axis=1).count(axis=1)
    cog=f if y<=2015 or y==2020 else f.with_name('Cognition.dta' if y==2018 else 'Cognition_Depression.dta')
    start=9 if y<=2018 else 16 if y==2020 else 51
    dc=[f'dc{i:03}' for i in range(start,start+10)]
    orient=['dc002','dc003'] if y<=2015 else ['dc005_w4','dc002_w4'] if y==2018 else ['dc112','dc110'] if y>=2022 else ['dc004','dc002']
    cs=a.data(cog,dc+orient).reindex(o.index)
    points=pd.DataFrame(index=o.index)
    for i,c in enumerate(dc):
        v=sane(cs,c,[1,2,3,4]);points[c]=4-v if i in [4,7] else v-1
        if i in [0,2,3,6,8,9]:
            deficit('cesd_'+str(i+1),points[c]/3,c,'负向症状原码1–4 → 0、1/3、2/3、1')
    o['cesd_n_valid']=points.count(axis=1);o['cesd10']=points.sum(axis=1,min_count=10)
    o['depression']=threshold(o.cesd10,10)
    for c,key in zip(orient,['weekday','season']):
        levels=b.meta(cog).variable_value_labels[c];err=next(k for k,v in levels.items() if re.search(r'not OK|error|incorrect',v,re.I))
        deficit('orientation_'+key,col(cs,c).map({1:0,err:1}).astype('Float64'),c,'正确0，错误1；未测/拒答/不知道留缺失')
    sr='da002' if y<=2018 else 'da001'
    health=threshold(sane(d,sr,range(1,6)),3)
    if y<=2015:health=health.combine_first(threshold(sane(d,'da001',range(1,6)),4))
    deficit('self_rated_fair_poor',health,sr+(';da001' if y<=2015 else ''),'一般或更差=1；按各版量表文字对齐')
    mat=pd.DataFrame(items,index=o.index)
    assert len(items)>=30
    o['fi_n_valid']=mat.count(axis=1);o['frailty_index']=mat.mean(axis=1).where(o.fi_n_valid>0.8*len(items))
    o['frailty']=threshold(o.frailty_index,.25)
    for key,(src,rule) in maps.items():FI_LIST.append(dict(year=y,item=key,variables=src,rule=rule,
        file=str((cog if key.startswith(('orientation','cesd')) else f).relative_to(b.ROOT)),weight=1,valid_n=int(mat[key].count())))
    hip=['da025'] if y<=2015 else ['da025','da025_w4'] if y==2018 else ['da025','da026'] if y==2020 else ['da043','da044']
    fall=['da023'] if y<=2015 else ['da023','da023_w4'] if y==2018 else ['da022','da023'] if y==2020 else ['da040','da041']
    def branch(codes):
        # 互斥访谈分支：任何有效答是为1，至少一项有效且均否为0。
        vals=[col(d,c).map({1:1,2:0}).astype('Float64') for c in codes]
        return pd.concat(vals,axis=1).max(axis=1)
    o['hip_fracture']=branch(hip);o['fall']=branch(fall)
    sensory=(['da033','da034','da039'] if y<=2018 else ['','',''] if y==2020 else ['da057','da058','da065'])
    for key,c in zip(NCO_CAND[2:5],sensory):
        levels=b.meta(f).variable_value_labels.get(c,{})
        poor=[k for k,v in levels.items() if re.search(r'poor|blind|deaf',v,re.I)]
        good=[k for k,v in levels.items() if re.search(r'good|excellent|fair',v,re.I)]
        valid=sane(d,c,poor+good);o[key]=valid.isin(poor).astype('Float64').where(valid.notna())
    cat=['da035','da035_w2_1','da035_w2_2'] if y<=2018 else [] if y==2020 else ['da059','da062']
    o['cataract_surgery']=branch(cat) if cat else np.nan
    if y in (2011,2015):
        cs=[f'da010_10_s{i}' for i in range(1,5)]
        answered=d[cs].isin([1,2,3,4]).any(axis=1)
        for i,k in [(1,'gi_med_chinese'),(2,'gi_med_western'),(4,'gi_no_treatment')]:
            o[k]=d[cs[i-1]].eq(i).astype('Float64').where(answered)
        o['sleep_hours']=col(d,'da049').where(col(d,'da049').between(0,24))
    return unique(o)

def laboratory(year,base,mapping,wave):
    lab=a.labs(year,base,mapping)
    lab['log_crp']=np.log(lab.crp.where(lab.crp>0))
    lab['microcytic_anemia']=lab.anemia & (lab.mcv<80)
    lab['thrombocytosis']=lab.plt>=450
    lab['phr']=lab.plt/lab.hb.where(lab.hb>0)
    lab['tyg']=np.log((lab.tg*lab.glu/2).where((lab.tg>0)&(lab.glu>0)))
    fast_col='qc1_va003' if year==2011 else 'bl_fasting'
    levels=b.meta(b.B11 if year==2011 else b.B15).variable_value_labels.get(fast_col,{1:'Yes',2:'No'})
    fast_yes=[k for k,v in levels.items() if 'yes' in v.lower() or ('fast' in v.lower() and not re.search(r'non|not',v,re.I))]
    lab['fasting_yes']=lab.fasting.isin(fast_yes).astype('boolean').where(lab.fasting.isin([1,2]))
    lab['tyg_fasting']=lab.tyg.where(lab.fasting_yes.fillna(False))
    if year==2015:lab['tg_topcode_raw']=col(a.data(b.B15,['bl_top_coding_tg']),'bl_top_coding_tg').reindex(base.index)
    qs={k:float(lab[k].quantile(.75)) for k in ('crp','wbc','plt')}
    lab['inflammation_burden']=pd.concat([lab.crp>3,lab.wbc>=qs['wbc'],lab.plt>=qs['plt'],lab.anemia],axis=1).astype('Float64').sum(axis=1,min_count=4)
    gi=wave.gi.reindex(lab.index)
    for name,test in [('main',lab.high_crp|lab.anemia),('strict',(lab.crp>3)|lab.anemia)]:
        ph=pd.Series(pd.NA,index=lab.index,dtype='Int8')
        ph.loc[gi.eq(0)]=0;ph.loc[gi.eq(1)&~test]=1;ph.loc[gi.eq(1)&test]=2
        # 本波三分类针对有血检的受访者，包括有记录但个别指标缺失者。
        ids=a.data(b.B11 if year==2011 else b.B15).index
        lab['gi_pheno_'+name]=ph.where(lab.index.isin(ids))
    lab['flag_crp_gt10']=lab.crp>10
    return lab,qs

def early_life(base,h):
    fam=a.data(b.LH/'Family_Information.dta',['c3_a','c3_bs1','c3_bs2','c3_bs3','c4']).reindex(base.index)
    out=pd.DataFrame(index=base.index)
    out['flag_lh_2014']=base.index.isin(a.data(b.HLH).index)
    out['child_health_hs002']=sane(a.data(b.LH/'Health_History.dta',['hs002']).reindex(base.index),'hs002',range(1,6))
    out['child_food_shortage']=a.flag(fam.c3_a,1,2);out['family_starvation']=a.flag(fam.c4,1,2)
    agecols=['c3_bs1','c3_bs2','c3_bs3'];answered=fam[agecols].isin([1,2,3]).any(axis=1)
    for k,v in enumerate(['0_5','6_12','13_17'],1):
        out['food_shortage_'+v]=fam[agecols].eq(k).any(axis=1).astype('boolean').where(answered|out.child_food_shortage.eq(False))
    rec=a.data(b.LH/'Residence.dta',[f'ac029{k}{v}' for k in 'abc' for v in ('','_1')]).reindex(base.index)
    birth=col(h,'rabyear').reindex(base.index).combine_first(col(a.data(b.DEM11,['ba002_1']),'ba002_1').reindex(base.index))
    out['birth_year_lh_link']=birth
    for k,name in [('a','clean_tap'),('b','flush_toilet'),('c','private_toilet')]:
        c='ac029'+k;year=col(rec,c+'_1');mode=col(rec,c)
        age=(year-birth).where((year>=birth)&(year<=2014))
        out[name+'_start_year']=year.where(mode.eq(1)&age.notna())
        out[name+'_access_mode']=mode.where(mode.isin([1,2,3]))
        out[name+'_age15_boundary']=age.eq(15).where(mode.eq(1)).astype('boolean')
        early=(age<15).where(age.notna()&age.ne(15)).astype('boolean')
        out[name+'_before15']=early.where(mode.eq(1)).mask(mode.eq(2).fillna(False),True).mask(mode.eq(3).fillna(False),False)
    out['child_sanitation_score']=out[['clean_tap_before15','flush_toilet_before15']].astype('Float64').sum(axis=1,min_count=2)
    return out

def covars(y,base,wave):
    w=1 if y==2011 else 3
    cov={'age':f'r{w}agey','sex':'ragender','rural':f'h{w}rural','hukou':f'r{w}hukou','education_harmonized':'raeducl',
         'marital':f'r{w}mstat','consumption_pc':f'hh{w}cperc','smokes_now':f'r{w}smoken','ever_smoked':f'r{w}smokev',
         'drank_last_year':f'r{w}drinkl','bmi':f'r{w}mbmi','waist_cm':f'r{w}mwaist','pa_vigorous':f'r{w}vgact_c',
         'pa_moderate':f'r{w}mdact_c','pa_light':f'r{w}ltact_c','sample_weight':f'r{w}wtrespb'}
    out=a.data(b.D,list(cov.values())).rename(columns={v:k for k,v in cov.items()}).reindex(base.index).apply(n)
    interview=a.data(b.demographics(y)).index
    out=out.where(pd.Series(out.index.isin(interview),index=out.index),axis=0)
    with np.errstate(divide='ignore',invalid='ignore'):
        out['log_consumption_pc']=np.log(out.consumption_pc.where(out.consumption_pc>0))
    out['smoking_status']=pd.Series(pd.NA,index=out.index,dtype='Int8')
    out.loc[out.ever_smoked.eq(0).fillna(False),'smoking_status']=0
    out.loc[(out.ever_smoked.eq(1)&out.smokes_now.eq(0)).fillna(False),'smoking_status']=1
    out.loc[out.smokes_now.eq(1).fillna(False),'smoking_status']=2
    for k,lower,upper in [('bmi',10,80),('waist_cm',40,180)]:
        out[k+'_qc_flag']=(~out[k].between(lower,upper)).where(out[k].notna()).astype('boolean')
        out[k+'_screened']=out[k].mask(out[k+'_qc_flag'].fillna(False))
    out['education_baseline_reported']=col(a.data(b.DEM11,['bd001']),'bd001').reindex(base.index)
    return out


def dates(year,month):
    year=n(year);month=n(month).where(n(month).between(1,12))
    return year+(month.fillna(1)-1)/12,year+month.fillna(12)/12

def vital(base,waves):
    idx=base.index
    h=a.data(b.D,['radyear','radmonth',*[f'r{i}{s}' for i in range(1,5) for s in ['iwstat','iwy','iwm']]]).reindex(idx)
    calendar={};signals={};points={};exact={};direct=[]
    def evidence(key,mask,time):
        signals[key]=pd.Series(time,index=idx,dtype='Float64').where(mask.fillna(False))
    def timed(key,d,yr,mo,allowed):
        v=col(d,yr);m=col(d,mo).where(allowed)
        end=dates(v,m)[1].where(v.between(1900,2024))
        points[key]=end;exact[key]=m.between(1,12)&end.notna()
    for y in (2011,2013,2014,2015,2018,2020,2021,2022,2023):
        dem=a.data(b.demographics(y)).index if y!=2014 else a.data(b.HLH).index
        live=pd.Series(idx.isin(dem),index=idx)
        if y in waves:live|=idx.isin(waves[y].index)
        if y==2015:live|=idx.isin(a.data(b.B15).index)
        year=pd.Series(float(y),index=idx,dtype='Float64');month=year*float('nan')
        if y in Y[:4]:
            w=W[y]; state=col(h,f'r{w}iwstat')
            hy=col(h,f'r{w}iwy');valid=hy.between(y-1,y+1)&state.eq(1)
            live|=state.eq(1).fillna(False)
            year=year.mask(valid.fillna(False),hy);month=col(h,f'r{w}iwm').where(valid)
            evidence(f'iwstat_{y}',state.isin([5,6]),float(y+1))
        if y>=2014:
            f=b.LH/'Sample_Infor.dta' if y==2014 else b.HEALTH[min(2023,y) if y<2021 else 2023].with_name('Sample_Infor.dta')
            d=a.data(f,['died','iyear','imonth']+(['res_wave'] if y>=2021 else [])).reindex(idx)
            if y>=2021:d=d.where(n(d.res_wave).eq(y),axis=0)
            v=col(d,'died');ry=col(d,'iyear');rm=col(d,'imonth')
            known=ry.between(y-1,y+1)&ry.notna()
            live|=v.eq(0).fillna(False)
            year=year.mask((known&v.eq(0)).fillna(False),ry)
            month=month.mask((known&v.eq(0)&rm.between(1,12)).fillna(False),rm)
            end=dates(ry,rm)[1].where(known,float(y+1))
            evidence(f'roster_{y}',v.eq(1),end)
        lo,hi=dates(year,month)
        calendar[y]=(lo.where(live),hi.where(live))
    lunar=pd.Series(False,index=idx)
    for y,f in [(2013,b.E13),(2020,b.E20)]:
        d=a.data(f,['exb001_1','exb001_2','exb002'])
        record=pd.Series(idx.isin(d.index),index=idx);d=d.reindex(idx)
        evidence(f'exit_{y}',record,float(y+1));direct.append(record)
        solar=col(d,'exb002').eq(1);lunar|=(record&~solar.fillna(False))
        timed(f'exit_{y}',d,'exb001_1','exb001_2',solar)
    d=a.data(b.EOL,['inw2xt','raxyear','raxmonth']).reindex(idx)
    record=col(d,'inw2xt').eq(1).fillna(False);direct.append(record)
    evidence('eol_2013',record,2014.);timed('eol_2013',d.where(record,axis=0),'raxyear','raxmonth',~lunar)
    evidence('va_2013',pd.Series(idx.isin(a.data(b.E13.with_name('Verbal_Autopsy.dta')).index),index=idx),2014.)
    timed('harmonized',h,'radyear','radmonth',~lunar)
    evidence('harmonized_2018',points['harmonized'].notna(),2019.)
    first=pd.DataFrame(signals).min(axis=1)
    dead=first.notna()
    assert dead.sum()==1974
    alive=pd.DataFrame({y:bounds[0] for y,bounds in calendar.items()}).max(axis=1)
    dates_df=pd.DataFrame(points);precision=pd.DataFrame(exact)
    # 年份一致且月/年精度不同，取最精细的可用上界。两个有效死亡年或有效月冲突则回退确认时间。
    date_year=np.ceil(dates_df.astype(float)-1e-8)-1
    disagree=(date_year.nunique(axis=1)>1)|(dates_df.where(precision).nunique(axis=1)>1)
    lunar_years=dates_df.where(pd.DataFrame({k:lunar for k in dates_df}))
    # 农历日期未换算，年末可落在次年一二月，保留保守上界。
    dates_df=dates_df.mask(lunar_years.notna(),dates_df+2/12)
    reported=dates_df.min(axis=1)
    bad=(reported<=alive)|(reported>first)|disagree
    use=dead&reported.notna()&~bad.fillna(True)
    right=first.where(~use,reported)
    conflict=dead&(right<=alive)
    out=pd.DataFrame(index=idx)
    out['death_event']=dead.astype('Int8');out['death_exit_eol']=pd.concat(direct,axis=1).any(axis=1)
    out['death_t_left']=alive.mask(conflict);out['death_t_right']=right.mask(conflict)
    out['death_last_alive']=alive;out['death_first_confirmation_upper']=first
    out['death_date_disputed']=dead&reported.notna()&bad
    out['death_time_conflict']=conflict.fillna(False);out['death_used_reported_date']=use
    out['death_month_available_used']=use&precision.any(axis=1)
    years=pd.DataFrame({k:pd.Series(float(k.split('_')[-1]),index=idx).where(v.notna()) for k,v in signals.items()})
    out['death_ascertainment_year']=years.min(axis=1).astype('Int16')
    out['death_evidence_sources']=pd.DataFrame(signals).notna().sum(axis=1)
    assert (out.loc[~dead,'death_t_right'].isna()).all()
    assert (out.death_t_right.dropna()>out.death_t_left[out.death_t_right.notna()]).all()
    return out,calendar

def incident(values,calendar,mort,start):
    years=[y for y in Y if y>=start]
    initial=values[start];idx=initial.index
    o=pd.DataFrame(index=idx);o['baseline_prevalent']=initial.astype('Int8')
    at_risk=initial.eq(0).fillna(False)
    last=calendar[start][0].where(at_risk)
    left=last.copy();right=last.copy()*float('nan')
    first=pd.Series(pd.NA,index=idx,dtype='Int16');neg_follow=pd.Series(0,index=idx)
    death_stop=mort.death_t_right.combine_first(mort.death_first_confirmation_upper)
    for y in years[1:]:
        lo,hi=calendar[y];v=values[y]
        available=at_risk&first.isna()&lo.notna()&~(death_stop.notna()&(lo>=death_stop)).fillna(False)
        positive=available&v.eq(1).fillna(False)
        left=left.mask(positive,last);right=right.mask(positive,hi)
        first=first.mask(positive,y)
        negative=available&v.eq(0).fillna(False);neg_follow+=negative.astype(int)
        last=last.mask(negative,lo)
    o['first_year']=first;o['first_wave']=first.map(W).astype('Int8')
    o['t_left']=left.where(first.notna(),last);o['t_right']=right
    o['event']=first.notna().astype('Int8').where(at_risk)
    o['status']=pd.Series('baseline_unknown',index=idx,dtype='string')
    for mask,name in [(initial.eq(1),'prevalent'),(at_risk,'right_censored'),(at_risk&(neg_follow==0),'no_followup'),
                      (at_risk&mort.death_event.eq(1),'competing_death'),(first.notna(),'interval_event')]:
        o.loc[mask.fillna(False),'status']=name
    assert (right.dropna()>o.t_left[right.notna()]).all()
    return o

def write_frame(frame,path):
    b.regular_tree(path)
    with tempfile.NamedTemporaryFile(dir=path.parent,delete=False) as f:tmp=Path(f.name)
    try:
        if path.suffix=='.csv':frame.to_csv(tmp,index=False)
        else:
            key=['ID']+(['year'] if 'year' in frame else ['wave'] if 'wave' in frame else [])
            try:
                import pyarrow.parquet as pq
            except ImportError:
                # 独立科学环境通过本机匿名管道接收数据，不落盘复制受访者记录。
                runner=Path(os.environ.get("CHARLS_MODEL_PYTHON",sys.executable))
                script="""import sys,pandas as pd,pyarrow.parquet as pq
d=pd.read_pickle(sys.stdin.buffer)
p=sys.argv[1];key=sys.argv[2:]
d.to_parquet(p,index=False,compression='zstd')
f=pq.ParquetFile(p)
assert f.metadata.num_rows==len(d) and f.schema_arrow.names==list(d.columns)
ids=f.read(columns=key).to_pandas()
assert not ids.duplicated(key).any() and ids.ID.notna().all()
"""
                with subprocess.Popen([str(runner),'-c',script,str(tmp),*key],stdin=subprocess.PIPE) as proc:
                    frame.to_pickle(proc.stdin);proc.stdin.close()
                    if proc.wait():raise RuntimeError('Parquet 导出或回读校验失败')
            else:
                frame.to_parquet(tmp,engine='pyarrow',index=False,compression='zstd')
                pf=pq.ParquetFile(tmp)
                assert pf.metadata.num_rows==len(frame) and pf.schema_arrow.names==list(frame.columns)
                check=pf.read(columns=key).to_pandas()
                assert not check.duplicated(key).any() and check.ID.notna().all()
        os.replace(tmp,path)
    finally:tmp.unlink(missing_ok=True)


def survival_panel(master,calendar):
    rows=[];idx=master.index;dead=master.death_event.eq(1)
    left=master.death_t_left;right=master.death_t_right
    land=master.flag_paired_blood&calendar[2015][0].notna()&~(right<=calendar[2015][0]).fillna(False)&~master.death_time_conflict
    aswave=master.death_ascertainment_year.replace({2014:2015}).map(W)
    prev=calendar[2011][0]
    for year in (2013,2015,2018,2020,2023):
        w=W[year];end=pd.Series(float(year+1),index=idx,dtype='Float64')
        visit_dates=[calendar[y][0] for y in Y if W[y]==w]
        last_this_wave=pd.concat(visit_dates,axis=1).max(axis=1)
        end=last_this_wave.fillna(end)
        end=end.mask(aswave.eq(w).fillna(False),master.death_first_confirmation_upper)
        end=pd.concat([end,prev],axis=1).max(axis=1)
        o=pd.DataFrame(index=idx);o['wave']=w;o['calendar_start']=prev;o['calendar_stop']=end
        o['eligible_landmark']=land&(w>3)
        o['since_2011_start']=prev-calendar[2011][0];o['since_2011_stop']=end-calendar[2011][0]
        o['since_2015_start']=(prev-calendar[2015][0]).clip(lower=0).where(o.eligible_landmark)
        if w==4:o['since_2015_start']=0.0*o.since_2015_start
        o['since_2015_stop']=(end-calendar[2015][0]).where(o.eligible_landmark)
        o['death_first_ascertained']=aswave.eq(w).fillna(False)
        o['entry_known_alive']=(left>=prev).fillna(False)&~master.death_time_conflict
        o['right_censor_interval']=~dead&(left>prev)&(left<=end)
        o['no_followup_after_entry']=~dead&(left==calendar[2011][0])
        valid=~master.death_time_conflict
        o['possible_event_interval']=dead&valid&(right>prev)&(left<end)&(end>prev)
        ev=pd.Series(pd.NA,index=idx,dtype='Int8')
        ev.loc[(valid&(left>=end)&(end>prev)).fillna(False)]=0
        ev.loc[(valid&dead&(left>=prev)&(right<=end)&(right>prev)).fillna(False)]=1
        o['interval_death']=ev;o['interval_death_landmark']=ev.where(o.eligible_landmark)
        o['death_event']=master.death_event;o['death_t_left']=left;o['death_t_right']=right
        o['followup_witnessed']=o.death_first_ascertained|pd.concat([calendar[y][0].notna() for y in Y if W[y]==w],axis=1).any(axis=1)
        rows.append(o.reset_index());prev=end
    return pd.concat(rows,ignore_index=True)

def qc(tables):
    result=[]
    for table,frame in tables.items():
        for name,s in frame.items():
            if name=='ID':continue
            total=len(s);valid=s.dropna()
            row=dict(table=table,variable=name,n=total,nonmissing=len(valid),missing=total-len(valid),
                missing_pct=round(100*(total-len(valid))/total,3),dtype=str(s.dtype))
            if pd.api.types.is_numeric_dtype(s) and len(valid):
                arr=valid.to_numpy(dtype=float);finite=arr[np.isfinite(arr)]
                row['nonfinite_n']=len(arr)-len(finite)
                if len(finite):
                    lo,q1,med,q3,hi=np.quantile(finite,[0,.25,.5,.75,1])
                    row.update(min=lo,p25=q1,median=med,p75=q3,max=hi)
                    if len(np.unique(finite))>10 and q3>q1:
                        row['outside_3iqr_n']=int(((finite<q1-3*(q3-q1))|(finite>q3+3*(q3-q1))).sum())
            result.append(row)
    return pd.DataFrame(result)

def main():
    mapping=a.inputs()
    if not (A/'03_qu011_and_diff_audit.md').is_file():raise RuntimeError('请先运行专项审计 02a')
    base=a.cohort();idx=base.index
    FI_LIST.clear()
    waves={y:annual_health(y) for y in Y}
    v,cal=vital(base,waves)
    w6,w6years,_=a.wave6()
    life=early_life(base,a.data(b.D,['rabyear']))
    m=a.join(life,v)
    f15=pd.Series(idx.isin(a.data(b.B15).index),index=idx)
    m['flag_paired_blood']=f15
    m['flag_w6_observed']=idx.isin(set.union(*(set(a.data(b.demographics(y)).index) for y in Y[-3:])))
    m['flag_cancer_2011']=waves[2011].cancer.reindex(idx).astype('Int8')
    m['flag_main_analysis']=~m.flag_cancer_2011.eq(1).fillna(False)
    m['flag_cancer_known_negative']=m.flag_cancer_2011.eq(0).fillna(False)
    for k,k2 in [('uc','uc'),('cd','cd'),('any_ibd','any_ibd'),('ibd_with_gi_diag','any_ibd_diag')]:m['w6_'+k]=w6[k2].reindex(idx)
    qs={};per={};long=[]
    for y in Y:
        visit=waves[y].reindex(idx).copy()
        visit['health_observed']=idx.isin(a.data(b.HEALTH[y]).index)
        visit['demographics_observed']=idx.isin(a.data(b.demographics(y)).index)
        visit['live_observed']=cal[y][0].notna()
        visit['visit_lower'],visit['visit_upper']=cal[y]
        if y in (2011,2015):
            lab,qs[y]=laboratory(y,base,mapping,visit)
            visit=a.join(a.join(visit,lab),covars(y,base,visit))
        if y>=2021:
            for k,k2 in [('uc','uc'),('cd','cd'),('any_ibd','any_ibd'),('ibd_with_gi_diag','any_ibd_diag')]:
                visit['qu011_'+k]=w6years[y][k2].reindex(idx)
        per[y]=visit
        m=a.join(m,public_name(visit,y))
    trajectory=(m.gi_pheno_main_2011.eq(2).astype('Int8')+2*m.gi_pheno_main_2015.eq(2).astype('Int8')).where(f15)
    m['gi_trajectory']=trajectory
    for k in ('log_crp','hb'):
        m['cummean_'+k]=((m[k+'_2011']+m[k+'_2015'])/2).where(f15)
    for k in ('crp','hb'):
        delta=(m[k+'_2015']-m[k+'_2011']).where(f15)
        m['delta_'+k]=delta
        m['pct_change_'+k]=100*delta/m[k+'_2011'].where(m[k+'_2011']>0)
        duration=cal[2015][0]-cal[2011][0]
        m['annual_change_'+k]=delta/duration.where(duration>0)
    nco_rows=[]
    for key in NCO_CAND:
        sums=[];totals=[]
        for y in Y:
            present=per[y].health_observed;sums.append(int(per[y].loc[present,key].count()));totals.append(int(present.sum()))
        nco_rows.append([key,*[f'{k}/{den}' for k,den in zip(sums,totals)],int(sum(totals[1:])-sum(sums[1:])),round(100*(1-sum(sums[1:])/sum(totals[1:])),2),all(sums)])
    candidates=[row for row in nco_rows if row[-1] and row[0]!='fall']
    nco=min(candidates,key=lambda row:row[-3])[0]
    outcomes={'gi':'gi','depression':'depression','adl':'adl','iadl':'iadl_common5','frailty':'frailty','cvd':'cvd','nco':nco}
    inc_rows=[]
    for key,var in outcomes.items():
        for start in [2011,2015]:
            seq={y:per[y][var].where(f15) if start==2015 else per[y][var] for y in Y if y>=start}
            inc=incident(seq,cal,v,start)
            prefix=('inc_' if start==2011 else 'lm_inc_')+key+'_'
            m=a.join(m,inc.add_prefix(prefix))
            denom=f15 if start==2015 else pd.Series(True,index=idx)
            counts=inc.loc[denom,'status'].value_counts()
            inc_rows.append([start,key,int(denom.sum()),int(inc.baseline_prevalent.eq(1).sum()),
                int(denom.sum()-inc.baseline_prevalent.count()),int(inc.baseline_prevalent.eq(0).sum()),
                int(inc.event.sum()),int(counts.get('competing_death',0)),int(counts.get('right_censored',0)),int(counts.get('no_followup',0))])
    flags=['flag_cancer_2011','flag_main_analysis','flag_paired_blood','flag_lh_2014','flag_w6_observed']
    shared=list(dict.fromkeys(flags+list(life)+list(v)+['gi_trajectory','cummean_log_crp','cummean_hb','delta_crp','delta_hb']+
                             [k for k in m if k.startswith(('inc_','lm_inc_'))]))
    for y in Y:
        d=a.join(per[y],m[shared])
        for key in outcomes:
            name='inc_'+key
            event_year=m[name+'_first_year']
            d[name+'_first_this_year']=event_year.eq(y).fillna(False).astype('Int8').where(m[name+'_event'].notna())

        d['year']=y;d['wave']=W[y];d['nco']=d[nco]
        d['t_since_2011']=d.visit_lower-cal[2011][0]
        d['t_since_2015']=(d.visit_lower-cal[2015][0]).where(f15&(y>=2015))
        long.append(d.reset_index())
    long=pd.concat(long,ignore_index=True);surv=survival_panel(m,cal)
    wide=unique(m).reset_index()
    assert len(wide)==11417 and f15.sum()==7423 and not long.duplicated(['ID','year']).any()
    assert len(long)==len(m)*len(Y) and len(surv)==len(m)*5 and not surv.duplicated(['ID','wave']).any()
    assert sorted(trajectory.dropna().unique())==[0,1,2,3]
    counts=dict(start_demography_blood=11847,excluded_age_or_interview=84,remaining_with_age_interview=11763,
                excluded_age_lt45=346,baseline=len(m),cancer_positive=int(m.flag_cancer_2011.sum()),cancer_unknown=int(m.flag_cancer_2011.isna().sum()),
                after_excluding_known_cancer=int(m.flag_main_analysis.sum()),confirmed_cancer_negative=int(m.flag_cancer_known_negative.sum()),
                paired_blood=int(f15.sum()),paired_after_excluding_known_cancer=int((f15&m.flag_main_analysis).sum()),
                paired_confirmed_cancer_negative=int((f15&m.flag_cancer_known_negative).sum()),life_history=int(m.flag_lh_2014.sum()),
                wave6_observed=int(m.flag_w6_observed.sum()),crp_gt10_2011=int(m.flag_crp_gt10_2011.sum()),crp_gt10_2015=int(m.flag_crp_gt10_2015.sum()))
    tabs={'master':wide,'long':long,'survival':surv}
    for key,d in tabs.items():write_frame(d,OUT/f'charls_gi_inflamm_{key if key!="survival" else "survival_panel"}.parquet')
    fi=pd.DataFrame(FI_LIST);write_frame(fi,A/'fi_item_manifest.csv')
    summary=qc(tabs);write_frame(summary,A/'master_cohort_qc_summary.csv')
    a.atomic_text(A/'strobe_flow_counts.json',json.dumps(counts,ensure_ascii=False,indent=2)+'\n')
    report(m,per,counts,inc_rows,nco_rows,nco,qs,fi,summary,tabs)



def report(m,per,c,incs,ncos,nco,qs,fi,qc_table,tabs):
    r=b.Report();r.lines=['# CHARLS 2011–2023 消化道疾病与炎症主队列','']
    labels=['2011 人口学与血检交集','排除基线年龄缺失或无整合访谈','有年龄且有访谈','排除不足45岁','核心基线血检队列',
        '基线报告癌症','基线癌症状态未知','排除已知基线癌症后','仅确认为无基线癌症','双期血检',
        '双期且排除已知基线癌症','双期且确认为无基线癌症','2014 生命历程','Wave 6 人口学实际受访',
        '2011 CRP>10 mg/L','2015 CRP>10 mg/L']
    r.section('队列纳排与分析标志',['项目','人数','机器字段'],[[lab,v,key] for lab,(key,v) in zip(labels,c.items(),strict=True)])
    r.section('波次覆盖与可计分人数',['年','人口学','健康问卷','GI','CES-D 10项齐全','ADL','IADL共同5项','FI','心脏病或卒中'],
        [[y,int(d.demographics_observed.sum()),int(d.health_observed.sum()),*[int(d[k].count()) for k in ['gi','cesd10','adl','iadl_common5','frailty_index','cvd']]] for y,d in per.items()])
    r.section('血检阈值与表型',['年','CRP P75 (mg/L)','WBC P75 (10⁹/L)','PLT P75 (10⁹/L)','口径','无GI','非炎症GI','Inflamm-GI','血检队列内无法分类'],
        [[y,*[round(qs[y][k],3) for k in ('crp','wbc','plt')],p,*[int(per[y]['gi_pheno_'+p].eq(i).sum()) for i in range(3)],
            (c['baseline'] if y==2011 else c['paired_blood'])-per[y]['gi_pheno_'+p].count()] for y in qs for p in ['main','strict']])
    r.section('双期轨迹',['2011→2015','人数'],[[l,int(m.gi_trajectory.eq(i).sum())] for i,l in enumerate(['持续无 Inflamm-GI','缓解','新出现','持续 Inflamm-GI'])]+[['双期内信息不足',int((m.flag_paired_blood&m.gi_trajectory.isna()).sum())]])
    r.section('生命历程覆盖',['字段','有效人数','阳性或各分值人数'],[[k,m[k].count(),', '.join(f'{i:g}={int(v)}' for i,v in m[k].dropna().astype(float).value_counts().sort_index().items())] for k in ['child_health_hs002','child_food_shortage','food_shortage_0_5','food_shortage_6_12','food_shortage_13_17','family_starvation','clean_tap_before15','flush_toilet_before15','private_toilet_before15','child_sanitation_score']])
    r.section('死亡证据与定时',['核查','人数'],[[name,int(m[k].sum())] for name,k in [('全部来源去重死亡','death_event'),('直接 Exit/EOL 证据','death_exit_eol'),('采用报告的死亡年或年月上界','death_used_reported_date'),('其中可按月定位','death_month_available_used'),('日期冲突或超出可行区间，退回确认上界','death_date_disputed'),('存活与死亡确认顺序冲突，区间留缺失','death_time_conflict')]]+
        [['右删失',int(m.death_event.eq(0).sum())],['双期血检人群死亡',int(m.loc[m.flag_paired_blood,'death_event'].sum())]])
    r.section('非致死结局，从各自风险集起算',['起点','结局','起始人数','起点已患','起点缺失','风险集','首次报告','无事件且死亡','有有效随访且右删失','无有效随访且存活状态未报告死亡'],incs)
    r.section('负对照候选的覆盖情况（有效回答数/该年健康模块受访数）',['候选',*map(str,Y),'随访缺失数','随访缺失%','每年至少1人有数据'],ncos)
    r.section('Wave 6 问卷报告',['标志','基线队列有效','其中阳性','双期有效','其中阳性'],
        [[k,m[k].count(),int(m[k].sum()),m.loc[m.flag_paired_blood,k].count(),int(m.loc[m.flag_paired_blood,k].sum())] for k in ['w6_uc','w6_cd','w6_any_ibd','w6_ibd_with_gi_diag']])
    r.section('数据使用说明',['领域','定义与适用范围'],[
        ['拼接和时间','原始11位个人ID在第9位后插入0，保留前导0。所有个人表合并前后断言唯一；血检人数按文件成员资格，单项血检缺失保留。2011–2020为W1–W5，2021/22/23同属W6。'],
        ['消化病','各波就地解释医生诊断、既往核实和新诊断。主口径炎症为CRP≥本波队列P75或>3；严格口径为>3。两者均纳入WHO贫血。GI阴性归0；GI阳性且足以确证任一条件即归2；无法排除时留缺失。'],
        ['血检','单位与血检源变量见 blood_and_wave_variable_map.csv。Hb男<13、女<12 g/dL；小细胞贫血另需MCV<80 fL。PLT≥450×10⁹/L提示血小板增多，病因无法由血常规确认。PHR=PLT/Hb；TyG=ln(TG×Glu/2)，另列仅空腹值。2011空腹1的解释与血检指南约92%空腹及原始分布一致，2015有明示数值标签。'],
        ['双期甘油三酯','2015另存bl_top_coding_tg原标志；TG封顶会影响TyG的高端分布。'],
        ['动态指标','累积均值要求两波均有效；delta=2015−2011，另列相对变化百分比和按访谈间隔折算的年变化。评分要求CRP>3、WBC≥P75、PLT≥P75、贫血四项完整。'],
        ['生命历程','hs002保留原有1–5级；c3_a及分龄多选记录17岁前家庭吃不饱；c4记录1958–1962年本人或亲人挨饿（双语问卷第49页）。ac029a为使用清洁自来水（含多户公用，2014双语问卷第8页）；b为水冲厕所，c为独用厕所。出生前即有=1，调查时尚无=0，否则比较起始年减出生年<15，矛盾或年份缺失留空。水与冲厕两项均有值才计算0–2分。开始使用的年份与15岁生日同年时先后未知，单独标记并保留缺失。'],
        ['CES-D 与功能','CES-D原码1–4映至0–3，第5项希望、第8项快乐反向，十项齐全，以≥10为阳性。ADL六项，IADL新发统一五项，较晚波次另存含电话六项；任一报告困难即阳性，阴性需各项可判。2011–2018依据官方衔接代码的本波路由：七项活动筛查均无困难且ADL题为系统空值时记无困难；其他缺失保留。'],
        ['衰弱指数',f'共{fi.item.nunique()}项，各波相同条目等权重；有效项比例严格>80%，总分为有效缺陷平均值，首次≥0.25为研究定义。移动/转移纳入ADL上下床；CES-D症状、认知定向及自评健康也入分。与GI区分，慢病项不含GI。条目及变量名见 fi_item_manifest.csv。'],
        ['区间时间','时间以公历小数年表示。访谈月已知时分别用月初和次月初作上下界，只有年份时用年初和次年初；最后活证为删失左界。Exit、EOL、死亡名册、口头尸检、Harmonized死亡标志/日期取并集。农历死亡年放宽至翌年二月底。各来源日期冲突时退回最早确认上界，两端倒置单独标记。'],
        ['离散面板','每人W2–W6五行。interval_death=1需整个死亡区间落在该时段，0需有活至期末的证据，其他留空。possible_event_interval保存区间跨越的可能时段。2011起算取基线访谈；2015 landmark限双期血检者，随访从W4开始。'],
        ['非致死结局','风险集要求起始波明确阴性。首阳左界为最后阴性访谈，右界为首次阳性访谈上界；按首阳波次与实际调查年双存储。缺席不作阴性，死亡竞争与未有效随访分列。睡眠/部分筛查回顾期依各波问卷，时间代表发现区间。'],
        ['负对照',f'本队列选 {nco}。纳入骨折或感官指标中各年均有有效值且总体缺失最少者；仅跌倒未必构成外伤。髋部骨折依据本波首次肯定报告，基线已报告者剔除。衰弱、用药及营养可能影响骨折，机制独立性仍需研究设计支持。'],
        ['Wave 6 IBD','近3个月症状或被医生告知的疾病，多选允许UC/CD重叠。只有W6有此条目；记录W6自报与同次访谈GI诊断共现，基线发病时间不可识别。专项报告提供所有问项、原始跳题与历史血检。'],
        ['协变量','2011及2015分别取本波问卷/体测或Harmonized衍生字段；受教育程度另保留基线原答。城乡、户口、婚姻、教育保留原码；消费为家庭人均值，正值取自然对数。吸烟0从未/1既往/2目前；另保留原烟草变量。BMI及腰围另提供研究质控版（分别保留10–80 kg/m²、40–180 cm）与越界标志。体力活动按强度分列，样本随机抽取或跳答保留缺失。'],
        ['质量控制','按表、字段统计缺失、极值、四分位数、非有限值。连续数值另计Q1−3×IQR至Q3+3×IQR之外的人次。标志保留；长表含未到访或无该模块的计划观察行，缺失率分母含这些行。']])
    r.section('回读验证',['输出','行','列','键'],[[key,len(d),len(d.columns),'ID' if key=='master' else 'ID、year' if key=='long' else 'ID、wave'] for key,d in tabs.items()]+[['QC 字段统计',len(qc_table),len(qc_table.columns),'table、variable'],['FI条目映射',len(fi),len(fi.columns),'year、item']])
    txt=r.render();a.atomic_text(A/'04_master_cohort_report.md',txt)
    print((A/'03_qu011_and_diff_audit.md').read_text(),end='')
    print(txt,end='')

if __name__=='__main__':
    main()

