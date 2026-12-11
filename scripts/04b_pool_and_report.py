"""Pool 60-iteration runs and incremental estimands, then publish aggregate tables."""
from pathlib import Path
import importlib, sys
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
a=importlib.import_module("04_assemble")
work=a.work
def frame(name,year):
    out=[]
    for f in sorted(work.glob(f"{year}_*/{name}.csv")):
        assert (f.parent/"main_done").is_file()
        out.append(pd.read_csv(f).assign(seed=int(f.parent.name.split("_")[1])))
    assert len(out)==20,name
    return pd.concat(out,ignore_index=True)
def scalar(x,keys,ratio=True):
    rows=[]
    for key,z in x.groupby(keys,sort=True):
        assert len(z)==z.seed.nunique()==20
        b=z.beta.mean(); u=np.mean(z.se**2); between=z.beta.var()
        var=u+1.05*between; se=np.sqrt(var)
        df=19*(1+u/(1.05*between))**2 if between>1e-25 else np.inf
        crit=stats.t.ppf(.975,df); fn=np.exp if ratio else lambda x:x
        row=dict(zip(keys,key if isinstance(key,tuple) else [key]))
        row.update(m=20,beta=b,se=se,estimate=fn(b),lower=fn(b-crit*se),upper=fn(b+crit*se),
                   p=2*stats.t.sf(abs(b/se),df) if se else np.nan,
                   within_var=u,between_var=between)
        for col in ['n','events','ref_n','ref_events','group_n','group_events','observations']:
            if col in z:
                row[col]=z[col].mean()
                row[col+"_min"]=z[col].min();row[col+"_max"]=z[col].max()
        rows.append(row)
    return pd.DataFrame(rows)
def joint(z,indices):
    bs=z[[f'b{i}' for i in indices]].to_numpy()
    assert len(bs)==z.seed.nunique()==20
    n=len(indices); U=np.array([[z[f'v{min(i,j)}{max(i,j)}'].mean() for j in indices] for i in indices])
    B=np.atleast_2d(np.cov(bs.T)); q=bs.mean(0);r=1.05*np.trace(np.linalg.solve(U,B))/n
    t=19*n; df=4+(t-4)*(1+(1-2/t)/r)**2 if r>1e-15 else np.inf
    F=q@np.linalg.solve(U,q)/(n*(1+r))
    return stats.f.sf(F,n,df) if np.isfinite(df) else stats.chi2.sf(n*F,n)
def compare(name,year,keys,identity=False):
    cc=pd.read_csv(work/"cca"/(name+".csv"))
    dat=frame(name,year)
    if identity:dat["beta"]=dat.estimate
    mi=scalar(dat,keys,not identity)
    cols=['n','events','estimate','lower','upper','p','ref_n','ref_events','group_n','group_events']
    old=cc[keys+[k for k in cols if k in cc]].rename(columns={k:k+'_cca' for k in cols})
    t=mi.merge(old,on=keys,validate="1:1");assert len(t)==len(mi)
    return t
def additions(t):
    keys=['model','outcome','term']
    for name,tab,y in [('components','MI_components',2011),('fi_incident','MI_FI_incidence',2011),('fi_adjusted','MI_FI_baseline_adjusted',2011),('landmark','MI_landmark_ref',2015)]:
        t[tab]=compare(name,y,keys)
    checks=[]
    for file,y in [('components',2011),('fi_incident',2011),('fi_adjusted',2011),('subgroup',2011),('landmark',2015)]:
        f=frame(file,y); cols=['seed','year','model','outcome','method','n','events','iterations','warning']
        if 'level' in f:cols.append('level')
        checks.append(f[cols].drop_duplicates().assign(analysis=file))
    t['MI_upgrade_fit_checks']=pd.concat(checks,ignore_index=True)
    base=a.read('cohort')
    lm=base[base.flag_paired_blood.eq(1) & base.gi_trajectory.notna()]
    unknown=lm.gi_trajectory.eq(0)&lm[['four_2011','four_2015']].isna().any(axis=1)
    t['landmark_ref_flow']=pd.DataFrame([dict(trajectory_classified=len(lm),unresolved_never=int(unknown.sum()),before_endpoint_exclusions=int((~unknown).sum()))])
    t['MI_FI_mixed']=compare('fi_slopes',2011,['variant','term'],True)
    t['FI_baseline_distribution']=pd.read_csv(work/'cca/fi_description.csv')
    ff=compare('subgroup',2011,keys+['level'])
    tests=frame('interaction',2011);rr=[]
    for (model,outcome),z in tests.groupby(['model','outcome']):
        rr.append(dict(model=model,outcome=outcome,interaction_p=joint(z,[1,2])))
    p=pd.DataFrame(rr);p['interaction_BH_q']=multipletests(p.interaction_p,method='fdr_bh')[1]
    orig=t['forest_subgroups'][['model','outcome','interaction_p','interaction_BH_q']].drop_duplicates()
    ff=ff.merge(p.merge(orig,on=['model','outcome'],suffixes=('','_cca')),on=['model','outcome'],validate='m:1')
    assert len(ff)==96 and len(p)==24
    t['MI_subgroups']=ff
    # Match the original complete-case analyses before accepting new imputations.
    for new,old,ids in [('MI_subgroups','forest_subgroups',['outcome','model','term','level']),
        ('MI_components','sensitivity_HR',['outcome','model','term']),
        ('MI_FI_incidence','FI_incidence',['outcome','model','term']),
        ('MI_FI_mixed','FI_mixed_slopes',['variant','term'])]:
        hist=t[old]
        if new=='MI_components':hist=hist[hist.model.eq('components')]
        chk=t[new].merge(hist,on=ids,validate='1:1',suffixes=('_new','_old'))
        assert len(chk)==len(hist) and np.array_equal(chk.n_cca,chk.n_old)
        assert np.allclose(chk.estimate_cca,chk.estimate_old,rtol=1e-6,atol=1e-9),new

    cif=frame('cif',2015)
    for _,z in cif.groupby(['group','time']):
        assert len(z)==20 and z.n.nunique()==z.events.nunique()==z.deaths.nunique()==1
    keep=['group','time','n','events','deaths','at_risk_8','last_time']
    c=cif.groupby(keep,as_index=False).CIF.mean()
    gray=cif.loc[cif.gray_p.gt(0),'gray_p'].unique()
    assert len(gray)==1 and (c.CIF.between(0,1)).all()
    c['gray_p']=gray[0]
    assert c.groupby('group').CIF.apply(lambda x:x.diff().dropna().ge(-1e-12).all()).all()
    t['MI_landmark_CIF']=c
    s=frame('spline',2015);t['MI_centered_Hb_RCS']=scalar(s,['outcome','value'])
    rows=[]
    for k,z in frame('spline_wald',2015).groupby('outcome'):
        rows.append(dict(outcome=k,p_overall=joint(z,[1,2,3]),p_nonlinear=joint(z,[2,3]),
                    **{f'k{i}':z[f'k{i}'].iloc[0] for i in range(1,5)}))
    t['MI_centered_Hb_tests']=pd.DataFrame(rows)
    for source in ['spline_tests','spline_curves']:
        t['original_'+source]=pd.read_csv(a.tables/('03_'+source+'.csv'))
    assert len(t['original_spline_tests'])==48
    old=work/'previous_results/tables/04_mi_diagnostics.csv'
    prev=pd.read_csv(old)
    t['mi_diagnostics']=t['mi_diagnostics'].merge(prev[['year','variable','classical_Rhat']].rename(columns={'classical_Rhat':'previous_30_Rhat'}),on=['year','variable'],validate='1:1')
def report(t):
    r=['# CHARLS 第 4b 步逻辑一致性升级','']
    terms={'cvd':'心血管事件','death':'全因死亡','frailty':'新发衰弱','iadl':'新发 IADL 失能','full':'完整 33 项','no_cesd':'去除抑郁，27 项','no_function':'去除 ADL/IADL，22 项','neither':'两类均去除，16 项','log_cons':'对数人均消费','heart':'心脏病史'}
    def table(head,cols,rows):
        r.extend(['## '+head,'','| '+' | '.join(cols)+' |','|'+'---|'*len(cols),*['| '+' | '.join(terms.get(str(v),str(v)) for v in x)+' |' for x in rows],''])
    def eff(x,d=3):return f'{x.estimate:.{d}f} ({x.lower:.{d}f} 至 {x.upper:.{d}f})'
    def pv(v):return f'{v:.3g}'
    def one(df,**kw):
        for k,v in kw.items():df=df[df[k]==v]
        assert len(df)==1
        return df.iloc[0]
    diag=t['mi_diagnostics']; mx=diag.classical_Rhat.max()
    r+=['两次访视各使用 20 条独立插补链，每链 60 轮，主随机种子 2026。以末 30 轮计算插补值链均值的经典 R̂。对心脏病和卒中的插补移除了由这两项共同决定的 CVD 入组状态及其随访时间，其他结局辅助项继续使用。保留原观测值，协变量插补后无缺失。', '']
    table('链均值诊断',['年度','诊断变量数','最高 R̂','对应变量','R̂ ≥1.05 项数'],[[y,len(z),f'{z.classical_Rhat.max():.4f}',z.loc[z.classical_Rhat.idxmax(),'variable'],sum(z.classical_Rhat>=1.05)] for y,z in diag.groupby('year')])
    z=t['MI_components'];table('GI 内部仅高 CRP 相对仅贫血',['结局','总 N / 事件','MICE HR（95% CI）','P','CCA HR'],[[x.outcome,f'{x.n:,.0f} / {x.events:,.0f}',eff(x),pv(x.p),f'{x.estimate_cca:.3f}'] for x in z[z.term=='CRP_vs_anemia'].itertuples()])
    z=t['MI_FI_baseline_adjusted'];table('调整同定义基线连续 FI 后的新发衰弱',['FI 项数','GI 表型（相对无 GI）','N / 事件','调整前 HR','调整后 HR（95% CI）','P'],[[33 if x.model=='full' else 16,'非炎症' if x.term=='grp1' else '炎症',f'{x.n:,.0f} / {x.events:,.0f}',eff(one(t['MI_FI_incidence'],model=x.model,term=x.term)),eff(x),pv(x.p)] for x in z.itertuples()])
    r+=['两种定义分别采用自身的基线分数、非衰弱风险集和首次过阈事件。校正起始缺陷负荷后，Inflamm-GI 的两项 HR 均向 1 靠近。','']
    z=t['MI_FI_mixed'];table('连续 FI 的炎症型 GI 与无 GI 差值',['FI 定义','基线截距差（95% CI）','年斜率差（95% CI）','斜率 P'],[[k,eff(one(z,variant=k,term='grp2'),5),eff(one(z,variant=k,term='grp2:time'),5),pv(one(z,variant=k,term='grp2:time').p)] for k in ['full','no_cesd','no_function','neither']])
    z=t['MI_landmark_ref'];table('洁净参照与原参照的同样本比较',['结局','双期轨迹','双期 G0 参照 HR（95% CI）','原 never 参照 HR（95% CI）'],[[k,n,eff(one(z,outcome=k,term=f'grp{j}',model='clean')),eff(one(z,outcome=k,term=f'grp{j}',model='same_sample_never')) if j<=3 else '—'] for k in ['death','frailty'] for j,n in enumerate(['缓解','新发','持续','双期无 GI 且至少一期 G1','其余可分型 never'],1)])
    n=one(z,model='clean',term='grp2',outcome='death');prev=one(z,model='same_sample_never',term='grp2',outcome='death')
    r+=[f'同样本内，新发组的死亡 HR 从 {prev.estimate:.3f} 变为 {n.estimate:.3f}，相对变化 {100*(n.estimate/prev.estimate-1):+.1f}%。洁净参照下的区间'+('跨 1，不能确认死亡风险降低。' if n.lower<=1<=n.upper else '未跨 1。'),'']
    flow=t['landmark_ref_flow'].iloc[0]
    r+=[f'在 {flow.trajectory_classified:,} 名轨迹可分型者中，{flow.unresolved_never:,} 名两期均未达到 Inflamm-GI 的受访者无法确认两期四分组。余下 {flow.before_endpoint_exclusions:,} 人再按具体结局进入风险集。比较参照组的两列使用相同风险集。更换参照可衡量参照混合的影响，仍有混杂与选择的可能。','']
    c=t['MI_landmark_CIF'];table('2015 起八年新发衰弱累积发生率',['轨迹','基线风险集','衰弱 / 竞争死亡','八年仍在观察','标准化 CIF'],[[['持续未达炎症型','缓解','新发','持续炎症型'][int(v.group)],int(v.n),f'{v.events} / {v.deaths}',int(v.at_risk_8),f'{100*v.CIF:.2f}%'] for v in c[c.time==8].itertuples()])
    r += [f'Fine–Gray 模型按 2015 风险集协变量分布边际标准化，死亡为竞争事件，非致死和死亡事件使用观察上界。图中为 20 条标准化曲线的逐时点平均。未调整四组 Gray 检验 P={pv(c.gray_p.iloc[0])}。','']
    tail_n=int(c[(c.time==8)&(c.group==3)].at_risk_8.iloc[0])
    r += [f'持续炎症型组在八年时仍处于观察中的仅 {tail_n} 人，该组曲线尾部的绝对风险估计需谨慎解读。','']
    s=t['MI_centered_Hb_RCS'];u=t['MI_centered_Hb_tests'];table('性别校准的 2015 年 Hb 与结局',['结局','约低于 WHO 界值 2 g/dL 的实际横坐标','HR（95% CI）','总体 P','非线性 P'],[[k,f'{x.value:.2f}',eff(x),pv(one(u,outcome=k).p_overall),pv(one(u,outcome=k).p_nonlinear)] for k,v in s.groupby('outcome') for x in [v.iloc[np.argmin(abs(v.value+2))]]])
    for k,label in [('death','死亡'),('frailty','衰弱')]:
        z=s[s.outcome==k];v=z.iloc[np.argmin(abs(z.value+2))]
        r+=[f'{label}在低于性别界值约 2 g/dL 处'+('有风险升高的统计证据。' if v.lower>1 else '的点估计和区间不足以确认风险升高。'),'']
    sub=t['MI_subgroups'];q=sub[['model','outcome','interaction_p','interaction_BH_q']].drop_duplicates()
    r += [f'亚组 24 个预设交互检验采用 Rubin D1 联合检验，最小 P={pv(q.interaction_p.min())}，最小 BH q={pv(q.interaction_BH_q.min())}。96 个分层对比中，MICE 与 CCA 点估计方向一致 {sum((sub.estimate>1)==(sub.estimate_cca>1))} 个。各插补分层人数和事件数可变，明细保留均值与范围。','']
    w=one(t['W6_OR'],scope='all',origin='cumulative_mean',model='joint_CBC',outcome='cd',term='logCRP');au=one(t['W6_OOF_AUC'],scope='all',origin='cumulative_mean',model='joint_CBC',outcome='cd')
    r += [f'同一 CD 联合模型的折外 AUC 为 {au.auc:.3f}。累积 log-CRP 的条件 aOR 为 {eff(w)}，P={pv(w.p)}。该系数显示反向关联；联合 AUC 同时纳入其他血检指标与协变量，无法据此分配某一指标对区分度的贡献。','']
    return '\n'.join(r)
if __name__=="__main__":
    t=a.collect();additions(t)
    assert t['mi_diagnostics'].last_iterations.eq(30).all()
    diag=t['mi_diagnostics']
    vars_imp=t['mi_distribution'][['year','variable']].drop_duplicates()
    assert set(map(tuple,vars_imp.values))==set(map(tuple,diag[['year','variable']].values))
    assert np.isfinite(diag.classical_Rhat).all()
    complete=t['mi_trace'].groupby(['year','seed']).iteration.nunique()
    assert len(complete)==40 and complete.eq(60).all()
    src=[]
    import hashlib
    for pattern in ['04b_*','05a_generate_publication_figures.py','05b_export_manuscript_tables_and_lock.py']:
        for f in (a.root/'scripts').glob(pattern):
            src.append(dict(project_relative_path=str(f.relative_to(a.root)),bytes=f.stat().st_size,sha256=hashlib.sha256(f.read_bytes()).hexdigest()))
    t['provenance']=pd.concat([t['provenance'],pd.DataFrame(src)],ignore_index=True)
    summary=report(t)
    old_report=importlib.import_module("04_report").render(t,a.read("cohort"))
    old_report+='\n第 4b 步更新了 GI 组分、FI、亚组与洁净参照分析。本文原 CCA 压力测试继续作为对比；投稿主表和附表的 MICE 估计见 [第 4b 步升级报告](04b_coherence_upgrade_report.md)。\n'
    a.write(t,old_report)
    path=a.target/'04b_coherence_upgrade_report.md';path.write_text(summary,encoding='utf8')
    print(path.read_text(encoding='utf8'))

