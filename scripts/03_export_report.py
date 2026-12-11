"""Publish aggregate results, workbook and Chinese report after consistency checks."""
from pathlib import Path
import os,sys,json
import pandas as pd,numpy as np
from openpyxl import load_workbook
from statsmodels.stats.multitest import multipletests

ROOT=Path(__file__).resolve().parent.parent
work=Path(sys.argv[1]);target=ROOT/'results';tables=target/'tables'
outcomes=['death','frailty','depression','adl','iadl','cvd']
cn=dict(zip(outcomes,['死亡','新发衰弱','新发抑郁症状','新发 ADL 失能','新发 IADL 失能','新发心血管病']))
def rd(k):return pd.read_csv(work/(k+'.csv'),low_memory=False)
def multi(pattern):return pd.concat([pd.read_csv(f) for f in sorted(work.glob(pattern)) if not f.name.startswith('.')],ignore_index=True,sort=False)
def collect():
    co=multi('*_coef.csv');diag=multi('*_diag.csv');assert diag.model.is_unique
    assert not co.duplicated(['model','term']).any() and set(co.model)==set(diag.model)
    assert (diag.convergence==0).all() and np.isfinite(co.beta).all()
    full=co.merge(diag[['model','n','events']],on='model',validate='m:1')
    core=full[full.model.str.match('^(2011|2015)/')&full.term.str.startswith('grp')].copy()
    core=core.merge(diag[['model','year','outcome','exposure','adjustment','method']],on='model',validate='m:1')
    bf=full[full.model.str.startswith('backfill/')&full.term.str.startswith('grp')].copy()
    bf[['label','outcome','exposure','method']]=bf.model.str.split('/',expand=True)
    p=bf[bf.exposure.isin(['gi_2011','gi_pheno_main_2011'])].copy()
    q=bf[bf.exposure.isin(['r1digeste','harm_pheno'])].copy();q['exposure']=q.exposure.map({'r1digeste':'gi_2011','harm_pheno':'gi_pheno_main_2011'})
    keys=['outcome','exposure','term','method'];bf=p.merge(q,on=keys,suffixes=('_raw','_harm'),validate='1:1')
    assert (bf.n_raw==bf.n_harm).all() and (bf.events_raw==bf.events_harm).all()
    bf['HR_shift_percent']=100*(bf.estimate_harm/bf.estimate_raw-1)
    rcs=multi('spline_tests_*.csv');rcs['q_nonlinear_BH']=multipletests(rcs.p_nonlinear,method='fdr_bh')[1]
    med=rd('mediation');mc=rd('mediation_coefficients');assert med.boot_success.min()==1000 and mc.boot_success.min()==1000
    total=med[med.term.eq('total_RD')][['path','outcome','horizon_years','variable','lower','upper']].rename(columns={'lower':'te_lower','upper':'te_upper'})
    med=med.merge(total,on=['path','outcome','horizon_years','variable'],validate='m:1');med['total_CI_crosses_zero']=(med.te_lower<=0)&(med.te_upper>=0)
    rx=rd('risk_interaction');assert (rx.boot_success==500).all()
    # Null tests for individual absolute risks are not inferential contrasts.
    rx.loc[rx.term.str.startswith('risk_G'),'p']=np.nan
    t={'table1_unweighted':rd('table1_unweighted'),'table1_weighted':rd('table1_weighted'),'primary_effects':core,
       'hazard_interaction':multi('core_*_interaction.csv'),'risk_interaction':rx,'risk_logit_coefficients':rd('risk_logit_coefficients'),
       'spline_tests':rcs,'spline_curves':multi('spline_curve_*.csv'),'iptw_balance':rd('iptw_balance'),
       'iptw_diagnostics':rd('iptw_diagnostics'),'propensity_coefficients':rd('propensity_coefficients'),
       'iptw_effects':full[full.model.str.startswith('IPTW/')&full.term.str.startswith('grp')],
       'mediation':med,'mediation_coefficients':mc,'w6_coverage':rd('w6_coverage'),'w6_symptoms':rd('w6_symptoms'),
       'w6_source_audit':rd('w6_source_audit'),'w6_prediction':rd('w6_prediction'),
       'w6_effects':full[(full.model.str.startswith('W6/') & full.term.str.match('^(exposure|log_crp|Hb_|PLT_|MCV_|trajectory|phenotype|repeated_GI|child_|any_water)'))|
          (full.model.str.startswith('same_visit/')&full.term.isin(['constipation','diarrhea','indigestion','gastritis','antibiotic','malnutrition']))],
       'backfill_comparison':bf,'reclassification':rd('reclass_baseline'),'all_coefficients':full,'model_diagnostics':diag,'environment':rd('environment')}
    for key,df in t.items():
        assert not df.empty,key
    return t

def num(x):return '—' if pd.isna(x) else f'{x:.4g}'
def est(r):return f'{r.estimate:.3f} [{r.lower:.3f}, {r.upper:.3f}], P={num(r.p)}'
def report(t):
    m=rd('cohort');c=t['all_coefficients'].set_index(['model','term']);dg=t['model_diagnostics'].set_index('model')
    def get(mid,term):return c.loc[(mid,term)]
    lines=['# CHARLS 消化病与炎症：2011–2023 年核心统计结果','']
    def para(x):lines.extend([x,''])
    def tab(title,head,rows):
        lines.extend(['## '+title,'','| '+' | '.join(head)+' |','|'+'|'.join(['---']*len(head))+'|'])
        for r in rows:lines.append('| '+' | '.join(str(x).replace('|','／') for x in r)+' |')
        lines.append('')
    di=t['model_diagnostics']
    deathid='2011/death/gi_pheno_main_2011/M3/cloglog'
    flow=json.loads((ROOT/'audit/strobe_flow_counts.json').read_text())
    full_deaths=pd.read_parquet(ROOT/'data_derived/charls_gi_inflamm_master.parquet',columns=['death_event']).death_event.sum()
    group_counts='、'.join(f'{n:,}' for n in m.gi_pheno_main_2011.value_counts().sort_index())
    para(f'排除{flow["cancer_positive"]}名已知基线癌症后共有{len(m):,}人，双期血检{int(m.flag_paired_blood.sum()):,}人。原始队列{int(full_deaths):,}例死亡中，本次起始队列有{int(m.death_event.sum()):,}例，双期有{int(m.loc[m.flag_paired_blood.eq(1),"death_event"].sum())}例。{int(m.death_time_conflict.sum())}例时间冲突从定时模型剔除。主口径三分类分别为{group_counts}人，另{m.gi_pheno_main_2011.isna().sum()}人无法分类。完全病例死亡主模型实际纳入{int(dg.loc[deathid,"n"]):,}人、{int(dg.loc[deathid,"events"]):,}例死亡。')
    para('各表顺序为效应估计 [95% CI] 和双侧 P。基线三分类参考为所有无 GI 者，四分类参考为无 GI 且无高炎症或贫血者，两种对照组的构成不同。')
    base_rows=[]
    for tabname,label in [('table1_unweighted','未加权'),('table1_weighted','血检加权')]:
        z=t[tabname]
        for name in ['age','crp','tg','glu']:
            q=z[(z.exposure=='gi_pheno_main_2011')&(z.variable==name)].sort_values('group')
            base_rows.append([label,name,*q.display.tolist(),num(q.iloc[0].p),num(q.iloc[0].max_abs_SMD)])
    tab('基线特征节选',['分析','变量','无GI','非炎症GI','Inflamm-GI','组间P','最大绝对SMD'],base_rows)
    rows=[]
    for k in outcomes:
        mm='cloglog' if k=='death' else 'Weibull';alt='Weibull' if k=='death' else 'FG_upper'
        p=f'2011/{k}/gi_pheno_main_2011/M3/';a=dg.loc[p+mm]
        rows.append([cn[k],f'{a.n:.0f}/{a.events:.0f}',est(get(p+mm,'grp1')),est(get(p+mm,'grp2')),est(get(p+alt,'grp2'))])
    tab('基线三分类与死亡、衰老结局',['结局','主模型 N/事件','非炎症 GI，HR','Inflamm-GI，HR','Inflamm-GI，死亡为 Weibull HR、其余为 sHR'],rows)
    check=t['primary_effects'];check=check[(check.year==2011)&(check.adjustment==3)&(check.exposure=='gi_pheno_main_2011')&(check.term=='grp2')].pivot(index='outcome',columns='method',values='estimate')
    shift=(100*(check.FG_mid/check.FG_upper-1)).dropna()
    para(f'对五项非致死结局，使用区间中点替代上界后，Inflamm-GI的Fine–Gray sHR相对变动范围为{shift.min():+.2f}%至{shift.max():+.2f}%。')
    rows=[];hh=t['hazard_interaction'];rr=t['risk_interaction']
    for k in outcomes:
        method='cloglog' if k=='death' else 'Weibull';id=f'2011/{k}/four_2011/M3/{method}';h=hh[hh.model.eq(id)].set_index('metric');r=rr[(rr.outcome==k)&(rr.horizon==12)].set_index('term')
        rows.append([cn[k],*[est(get(id,'grp'+str(j))) for j in (1,2,3)],num(h.loc['mult','p']),est(h.loc['RERI']),est(r.loc['RERI'])])
    tab('GI × 高炎症或贫血',['结局','G1 HR','G2 HR','G3 HR','乘性交互 P','HR尺度 RERI','12年风险尺度 RERI'],rows)
    r=rr[(rr.outcome=='death')&(rr.horizon==12)].set_index('term')
    para('G1仅有高炎症或贫血，G2仅有GI，G3两者兼有。死亡的12年标准化风险为'+ '、'.join(f'{100*r.loc["risk_G"+str(j),"estimate"]:.2f}%' for j in range(4))+f'。死亡风险尺度 AP 为 {est(r.loc["AP"])}，S 为 {est(r.loc["S"])}。G2风险低于G0，S的常规“协同倍数”解释不稳。RERI=RR₁₁−RR₁₀−RR₀₁+1，AP=RERI/RR₁₁，S=(RR₁₁−1)/(RR₁₀+RR₀₁−2)。死亡结果未支持协同放大；12年加法对比偏向次加性，但尾部最小删失存活概率仅{r.iloc[0].min_G:.3f}，也不能据此判定生物学拮抗或独立性。另见10年复算及各结局HR/sHR尺度交互。')
    rows=[]
    for k in outcomes:
        meth='cloglog' if k=='death' else 'Weibull';id=f'2015/{k}/gi_trajectory/M3/{meth}';f=dg.loc[id]
        rows.append([cn[k],f'{f.n:.0f}/{f.events:.0f}',*[est(get(id,'grp'+str(i))) for i in [1,2,3]]])
    tab('2015 landmark 双期轨迹，与持续无 Inflamm-GI 相比',['结局','N/事件','缓解 HR','新发 HR','持续 HR'],rows)
    s=t['spline_tests'];rows=[]
    for _,r in s[s.outcome=='death'].sort_values(['marker','GI_2015']).iterrows():
        rows.append([r.marker,'有' if r.GI_2015 else '无',r.knots,num(r.AIC3),num(r.AIC4),num(r.p_overall),num(r.p_nonlinear),r.stationary if pd.notna(r.stationary) else '无'])
    tab('双期平均指标与死亡的限制性立方样条',['指标','2015 GI','所选节点数','AIC₃','AIC₄','总体 P','非线性 P','样本内驻点'],rows)
    para(f'六项结局共{len(s)}项样条比较。P 为同风险集的嵌套似然比检验；节点数经AIC选择后的P属探索性。全部原尺度节点、导数变号驻点、二阶导变号点、曲线及点态CI均已导出。驻点不能直接用作临床切点。')
    bal=t['iptw_diagnostics'].iloc[0];pre=t['iptw_balance'].before.abs().max()
    para(f'稳定化IPTW分析有{int(bal.n):,}人，截尾点{bal.trim_p01:.3f}和{bal.trim_p99:.3f}，{int(bal.n_clipped)}人权重被截尾，有效样本量{bal.ESS:.1f}。最大绝对SMD从{pre:.4f}降至{bal.max_abs_SMD:.4f}，全部已建模协变量均低于0.1。')
    tab('IPTW 重估',['结局','非炎症GI vs 无GI','Inflamm-GI vs 无GI'],[[cn[k],est(get('IPTW/'+k+'/'+('cloglog' if k=='death' else 'Weibull'),'grp1')),est(get('IPTW/'+k+'/'+('cloglog' if k=='death' else 'Weibull'),'grp2'))] for k in ['death','frailty','depression','cvd']])
    med=t['mediation'];rows=[]
    groups=med[(med.horizon_years==8)&((med.outcome=='death')|((med.path=='B')&(med.outcome=='frailty')))].groupby(['path','outcome','variable'])
    for (path,k,v),df in groups:
        u=df.set_index('term');a=u.loc['joint_indirect_RD'];pct=u.loc['joint_mediated_pct']
        rows.append([path,v,cn[k],int(a.n),est(a),est(pct),'跨0' if pct.total_CI_crosses_zero else '未跨0'])
    tab('2015 后8年中介分解',['路径','暴露','结局','完整样本','联合间接风险差','中介百分比 %','总风险差CI'],rows)
    para('A在具有生命史、双期血检及相应风险集的人中估计。C3_a询问17岁前家庭缺粮；C4询问1958–1962年本人或亲人的挨饿史，覆盖人群可能在饥荒期间已成年或尚未出生。A_famine另限出生于1942–1962、至少一个饥荒年度处于0–16岁者；C4仍无法确认本人受饿。A的五种候选暴露同入模型，调整基线年龄和性别。水/冲厕合并为至少一项，独用厕所单列。各年四状态以无GI且无炎症贫血为参考，按2011→2015顺序分解。B以基线无GI为参考，2015年log-CRP、贫血与抑郁作为并行中介，调整基线人口、生活方式及共病。文件列出直接、总、各路径间接风险差与比例。')
    bmed=med.query('horizon_years == 8')
    para(f'中介采用可加结构均值模型、8年结局逆删失权重与按人重抽的1,000次有效Bootstrap；同时给出6年敏感性分析。CI为百分位法，P为Bootstrap SE的Wald检验，两者可在临界值附近不一致。8年删失存活概率范围{bmed.KM_G_horizon.min():.3f}–{bmed.KM_G_horizon.max():.3f}，部分模型线性预测超出[0,1]（最多{100*bmed.risk_predictions_outside_unit.max():.1f}%）；6年的相应删失存活概率为{med.loc[med.horizon_years.eq(6),"KM_G_horizon"].min():.3f}–{med.loc[med.horizon_years.eq(6),"KM_G_horizon"].max():.3f}。总效应接近0时中介百分比可为负值或超过100%。生存至复测、2014回顾测量、缺失、未测混杂及FI与CES-D条目重叠限制因果解释。')
    coverage=t['w6_coverage'];pred=t['w6_prediction'];sym=t['w6_symptoms'];rows=[]
    for k in ['w6_uc','w6_cd','w6_any_ibd','w6_ibd_with_gi_diag']:
        getcov=lambda y:coverage[(coverage.year==y)&(coverage.outcome==k)].iloc[0]
        a,b=getcov(2011),getcov(2015)
        rows.append([k,f'{a.cases}/{a.observed}',f'{b.cases}/{b.observed}',est(get('W6/2011/'+k+'/log_crp','exposure')),est(get('W6/2011/'+k+'/repeated_GI','exposure')),
          num(pred[pred.model.eq('W6/2011/'+k+'/joint_blood')].iloc[0].AUC_oof)])
    tab('Wave 6 近三个月自报与早期特征',['结局','基线阳性/可判','双期阳性/可判','2011 log-CRP OR','2011–2020 ≥2波GI OR','血检联合模型五折AUC'],rows)
    rows=[]
    for name in ['constipation','diarrhea','indigestion','gastritis','antibiotic','malnutrition']:
        sub=sym[(sym.group=='any_ibd')&(sym.symptom==name)].set_index('state')
        ss=lambda r:f'{int(r.hits)}/{int(r.valid)} ({r.percent:.1f}%)'
        rows.append([name,ss(sub.loc[1]),ss(sub.loc[0]),est(get('same_visit/any_ibd',name))])
    tab('同次访谈中的症状、用药与营养',['条目','任一IBD自报者','各次均未报IBD者','多因素调整 OR'],rows)
    para('症状比例按人统计在对应状态的同一次访谈中是否曾共报；模型按访谈拟合，以个人聚类，并同时调整六项、年度、近似访谈年龄、性别、基线城乡及代理标志。营养“不能确定”单独视为未知。全Wave 6源文件的417人另列审计表。无临床金标准，上述OR及AUC衡量对自报的关联和内部区分度，不能估计病理确诊的阳性预测值。')
    bf=t['backfill_comparison'];rows=[]
    for _,r in bf[(bf.method.isin(['cloglog','Weibull']))&(((bf.outcome=='death')&(bf.method=='cloglog'))|((bf.outcome!='death')&(bf.term=='grp2')))].iterrows():
        ef=lambda suff:f'{r["estimate_"+suff]:.3f} [{r["lower_"+suff]:.3f}, {r["upper_"+suff]:.3f}], P={num(r["p_"+suff])}'
        rows.append([cn[r.outcome],r.exposure+'/'+r.term,int(r.n_raw),ef('raw'),ef('harm'),f'{r.HR_shift_percent:+.2f}%'])
    tab('基线后波回填，在相同人员中复算',['结局','对比','共同N','原始前瞻','Harmonized','相对HR偏移'],rows)
    recl=t['reclassification'];dis=recl[recl.raw.isin([0,1])&recl.harmonized.isin([0,1])&recl.raw.ne(recl.harmonized)].Freq.sum()
    para(f'原专项审计的1,806例不一致以全波共同ID为分母。排除基线已知癌症后的本队列中，双侧可判且不一致者为{int(dis):,}人。各模型使用原始与整合定义均可判的共同样本；偏移为100×(整合HR/原始HR−1)，估计的是定义变更的影响。')
    para('**模型与质控。** M1为年龄、性别；M2增加城乡、农业与其他户口、教育、婚姻/伴侣、对数人均消费、吸烟、饮酒及质控BMI；M3再加指定11项共病。CVD风险集已排除既往心脏病/卒中，故模型移除两个常量。其他非致死结局均排除起点已患或不明。按模型取完整病例；死亡以外各自的确切分母见诊断表。Table 1提供分组分母、缺失、有效n、加权数/百分比、每一对组的SMD与总体检验；血检权重采用社区聚类的近似设计方差，未指定抽样分层。主回归不加调查权重，IPTW是单独的处理加权分析。')
    para('死亡cloglog采用波次基线率及个人时段长度，跨期死亡使用S(L)−S(R)而不是强分到某波；报告个人稳健SE。第二方法为Weibull区间似然，连同尺度参数的协方差由AFT变换到PH。非致死病因特异性模型在最后一次明确阴性处删失，假设观察及删失机制可忽略。Fine–Gray以首次阳性/死亡上界近似观测事件时间，另给两者区间中点版本；Breslow并列，按人稳健SE。sHR描述可观察到的首次报告，连续时间真实起病的精确sHR无法从这些区间唯一确定。')
    para('乘性交互及HR/sHR尺度RERI、AP、S使用完整协方差Delta法。12年及10年风险交互对四组分别估计删失分布、IPCW Logistic后边际标准化（仅干扰协变量加0.25弱岭惩罚，截距和暴露对比不惩罚），以500次按人重抽估计CI。所有固定时点分析假定删失在所用分层内独立；末期支持不足、竞争死亡前未访和完全病例选择均可改变估计。IPTW稳健方差以已估权重为条件。')
    para(f'模型诊断表含{len(di)}个拟合记录，收敛失败{int((di.convergence!=0).sum())}个；附系数、标准误、迭代、可用的似然、条件数与优化诊断。倾向评分、中介及固定时点风险的完整系数分别另表。所有预设对比均可在Excel及同名CSV检索；RCS另给48项非线性检验的BH校正。其余P值为未作多重比较校正的双侧检验。')
    return '\n'.join(lines)+'\n'

def publish(t):
    tmp=work/'publish';tmp.mkdir(exist_ok=True)
    book=tmp/'03_primary_results_summary.xlsx'
    with pd.ExcelWriter(book,engine='xlsxwriter',engine_kwargs={'options':{'strings_to_formulas':False,'strings_to_urls':False}}) as writer:
        for name,df in t.items():
            df.to_csv(tmp/(name+'.csv'),index=False)
            df.to_excel(writer,sheet_name=name,index=False)
            sheet=writer.sheets[name];sheet.freeze_panes(1,1);sheet.autofilter(0,0,len(df),len(df.columns)-1)
            for i,k in enumerate(df):
                width=max(len(k)+2,15)
                if k=='model':width=54
                if k in ['variable','term','display','method']:width=32
                sheet.set_column(i,i,width)
    verify=load_workbook(book,read_only=True,data_only=True)
    assert verify.sheetnames==list(t)
    for name,df in t.items():
        assert verify[name].max_row==len(df)+1 and verify[name].max_column==len(df.columns)
        assert pd.read_csv(tmp/(name+'.csv')).shape==df.shape
    verify.close()
    txt=report(t);(tmp/'03_statistical_report.md').write_text(txt,encoding='utf8')
    for f in tmp.iterdir():
        if f.name.startswith('.'):continue
        dest=target/f.name if f.suffix=='.md' else tables/f.name if f.suffix=='.xlsx' else tables/('03_'+f.name)
        os.replace(f,dest)
if __name__=='__main__':publish(collect())

