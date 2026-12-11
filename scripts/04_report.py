import numpy as np
import pandas as pd
cn={'death':'全因死亡','frailty':'新发衰弱','depression':'新发抑郁症状','adl':'新发ADL失能','iadl':'新发IADL失能','cvd':'新发心血管病','nco':'新发髋部骨折'}
labels={'age10':'年龄','female':'性别','rural':'城乡','nonag_hukou':'户口','education':'教育','married':'婚姻/伴侣','log_cons':'对数人均消费','smoke':'吸烟','drink':'饮酒','bmi5':'质控BMI','hypertension':'高血压','diabetes':'糖尿病','dyslipidemia':'血脂异常','heart':'心脏病','stroke':'卒中','lung':'慢性肺病','liver':'肝病','kidney':'肾病','arthritis':'关节炎/风湿病','asthma':'哮喘','memory':'记忆疾病'}
def pp(x):return f'{x:.4g}' if pd.notna(x) else '—'
def eff(r,s='',digits=3):
    return f'{r["estimate"+s]:.{digits}f} [{r["lower"+s]:.{digits}f}, {r["upper"+s]:.{digits}f}], P={pp(r["p"+s])}'
def render(t,m):
    lines=['# CHARLS 第4步：缺失数据与稳健性压力测试','']
    def par(x):lines.extend([x,''])
    def table(title,head,rows):
        lines.extend(['## '+title,'','| '+' | '.join(head)+' |','|'+'|'.join(['---']*len(head))+'|'])
        for row in rows:lines.append('| '+' | '.join(str(x).replace('|','／') for x in row)+' |')
        lines.append('')
    mi=t['mi_vs_CCA'];s=t['sensitivity_HR'];sh=t['revision_shift'];rev=t['revision_MICE']
    base='gi_pheno_main_2011';land='gi_trajectory';four='four_2011'
    def method(k):return 'cloglog' if k=='death' else 'Weibull'
    def sel(frame,**filters):
        for k,v in filters.items():frame=frame.loc[frame[k].eq(v)]
        assert len(frame)==1,filters
        return frame.iloc[0]
    def mr(k,g,gr=2,met=None):return sel(mi,model=g,outcome=k,term='grp'+str(gr),method=met or method(k))
    def sr(k,g,gr=2):return sel(s,model=g,outcome=k,term='grp'+str(gr))
    par('未四舍五入的HR、sHR、OR、区间、P值、分母与可直接绘图的亚组结果见[多工作表审计结果](tables/04_sensitivity_audit.xlsx)。下表的风险比参照组为无GI，四组析因参照G0（无GI且无炎症或贫血），轨迹参照两期均无Inflamm-GI。')
    f=t['flow'];rows=[]
    for _,r in f.iterrows():
        rows.append([r.year,r.start,r.untyped,r.typed,r.incomplete_covariates,r.complete_covariates,r.invalid_time_in_complete,r.cca,r.mi_time_valid])
    table('队列分母与真正可由插补恢复的人数',['起点','起始','表型/轨迹不明','暴露可判','协变量缺失','协变量完整','完整者中时间不可用','死亡CCA','死亡MICE'],rows)
    par('CCA与MICE均排除基线已知癌症。MICE仅补协变量。死亡时间倒置、无有效观察时间、暴露未知及非致死结局起点已患或状态不明均保持原定义。每个结局的实际人数、事件数和组别人数可在工作簿查阅。')
    miss=t['missingness'];rows=[]
    for k,g in miss.groupby('variable',sort=False):
        rr=[labels[k]]
        for y in [2011,2015]:
            a=g[g.year==y].iloc[0];rr.append(f'{a.missing}/{a.denominator} ({a.percent:.2f}%)');rr.append(a.only_this_missing)
        rows.append(rr)
    table('逐变量缺失，分母为暴露可判者',['协变量','2011 缺失','仅缺此项','2015 缺失','仅缺此项'],rows)
    mg=t['missing_groups'];rows=[]
    for y in [2011,2015]:
        for k,v,label in [('age','mean','年龄均值'),('sex','2','女性'),('phenotype','2','2011炎症GI／2015新发炎症GI'),('mortality','1','观察到死亡')]:
            a=sel(mg,year=y,variable=k,level=v);scale=1 if k=='age' else 100
            rows.append([y,label,f'{scale*a.complete:.2f}',f'{scale*a.missing:.2f}',f'{scale*a.difference:.2f} [{scale*a.diff_lower:.2f}, {scale*a.diff_upper:.2f}]',pp(a.p)])
    table('完整者与至少缺一项协变量者',['年','指标（均值或%）','完整','缺失','差值 [95% CI]','总体P'],rows)
    par('比较依据同年协变量完整性，类别P检验全分布；死亡比例未经随访时长校正。观察到的差异提示完全随机缺失假设成疑。仅凭观测资料不能证明MAR，也不能排除MNAR。')
    rows=[]
    for g,gr,desc in [(base,1,'非炎症GI'),(base,2,'Inflamm-GI'),(four,3,'G3 vs G0'),(land,3,'持续 vs 持续无')]:
        for k in (['death','frailty','iadl','cvd'] if g==four else list(cn)[:6]):
            a=mr(k,g,gr);b=mr(k,g,gr,'Weibull' if k=='death' else 'FG_upper')
            rows.append([desc,cn[k],f'{int(a.n_cca)}→{int(a.n)}',int(a.events),eff(a,'_cca'),eff(a),eff(b)])
    table('CCA与20次插补的Model 3',['暴露','结局','CCA→MICE人数','MICE事件','CCA HR','Rubin HR','死亡Weibull HR／非致死sHR'],rows)
    par(f"插补后，基线Inflamm-GI与首次衰弱（HR {eff(mr('frailty',base))}）和IADL失能（HR {eff(mr('iadl',base))}）仍有关联。死亡HR为{eff(mr('death',base))}。双期持续Inflamm-GI与2015年后首次衰弱的HR为{eff(mr('frailty',land,3))}。")
    tr=t['mi_diagnostics'];ma=tr.classical_Rhat.max()
    par(f'固定种子2026派生20个独立链种子；每链{int(tr.last_iterations.max())*2}次迭代。插补自变量含原暴露、全部Model 3协变量、各结局的事件/起点状态与随访时间。两年均对稀疏二元协变量采用弱正态先验的Logistic后验近似抽样；多分类项用多项回归，连续项用预测均值匹配。合并在log效应尺度上进行，采用Rubin总方差和t区间。后{int(tr.last_iterations.max())}轮链均值的最大经典R̂={ma:.3f}；链迹、链内/链间方差、Monte Carlo误差另表。')
    for year in [2011,2015]:
        a=tr[tr.year.eq(year)].set_index('variable');dist=t['mi_distribution']
        seeds=dist.loc[dist.year.eq(year),'seed'].nunique()
        par(f"{year}年{seeds}份插补均通过原观测值逐项不变和协变量无剩余缺失校验。消费、BMI的链均值R̂分别为{a.loc['log_cons','classical_Rhat']:.3f}和{a.loc['bmi5','classical_Rhat']:.3f}。")
    ss=t['rare_covariate_stress'];aa=[sel(ss,model='unknown_heart_stroke_set_'+str(j),outcome='frailty',term='grp2') for j in [0,1]]
    par(f'对2011年稀疏的既往心脏病和卒中，另将原来缺失者逐项全部置否或全部置是，其他协变量继续使用同一份插补。Inflamm-GI与衰弱的HR分别为{eff(aa[0])}和{eff(aa[1])}；该分析衡量这两项插补选择的影响。')
    par('死亡主模型按波次cloglog区间似然、个人稳健方差；第二估计为区间删失Weibull。未加权区间删失Weibull沿用第3步的模型信息矩阵方差，社区加权模型使用聚类稳健方差。竞争风险Fine–Gray取首次报告或死亡上界、个人聚类稳健方差。sHR对应首次可观察报告。')
    rows=[]
    for k in ['death','frailty','iadl']:
        for gr in [1,2]:
            r=[sr(k,g,gr) for g in ['access_common_reference','access_adjusted','access_plus_treatment']]
            rows.append([cn[k],gr,int(r[0].n),*[eff(a) for a in r]])
    table('医保、就医与治疗，在完全相同人员中逐层加入',['结局','GI组','共同N','Model 3','加医保/门诊/住院','再加GI治疗'],rows)
    par('2011医保用ea001s1–s10区分职工、居民、新农合、公费/救助/其他、多重及无保险，门诊取ed001、住院取ee003。治疗区分中药、西药、两者、其他与未治疗，无GI者为无GI治疗的结构参照。医保与医疗利用调整对非炎症GI死亡估计影响很小；加入治疗后向1移动。治疗取决于已诊断和病情严重度，变化不能单独归因于诊断可及性。')
    rows=[]
    for k in ['death','frailty','iadl','cvd']:
        a=[sr(k,'components',g) for g in [1,2,3,4]]
        tt=sel(t['component_contrasts'],model=k,term='CRP_vs_anemia')
        rows.append([cn[k],*[eff(r) for r in a],eff(tt)])
    table('GI表型组分：前四列参考无GI',['结局','GI两项均阴性','仅高CRP','仅贫血','双阳性','仅高CRP vs 仅贫血'],rows)
    par('组分判定要求GI阳性者的两项指标均可判。工作簿同时提供各组事件数、组内乘性交互以及双阳性与单阳性之间的正式对比。不同组的P值大小不足以判定驱动因素。')
    ca=sel(t['component_contrasts'],model='frailty',term='anemia_vs_noninfl');cb=sel(t['component_contrasts'],model='frailty',term='CRP_vs_anemia')
    par(f'在GI阳性者内部，仅贫血组相对两指标均阴性组的衰弱HR为{eff(ca)}。仅高CRP组相对仅贫血组的HR为{eff(cb)}，可见组分的关联并不相同。')
    rows=[]
    for g,label in [('strict','严格CRP>3或贫血'),('treated_GI_only','仅服用中/西药的GI'),('no_high_CRP','排除已知CRP>10'),('cancer_confirmed_negative','确认无癌'),('W2_lag','从W2重新起算'),('blood_weight_PSU','血检权重+社区聚类')]:
        rows.append([label,*[eff(sr(k,g)) for k in ['death','frailty','iadl','cvd']]])
    table('Inflamm-GI 临床与设计敏感性',['分析','死亡 HR','衰弱 HR','IADL HR','CVD HR'],rows)
    par('服药口径以无GI为参照，排除未服药或用药不明的GI；CRP排除仅针对已知>10者。W2滞后模型要求仍存活，非致死结局另要求W2明确阴性；延迟入组后重新计算风险时间。加权使用2011血检权重及社区PSU聚类方差，源数据未提供本分析可用的完整分层。双期同时排除任一血检CRP>10的结果、癌症未知排除数及所有结局另表。')
    rows=[]
    for k in list(cn)[:6]:
        a=mr(k,land,3)
        b=sr(k,'trajectory_no_high_CRP',3);c=sr(k,'trajectory_confirmed_negative',3)
        rows.append([cn[k],eff(a,'_cca'),eff(b),int(b.n),eff(c),int(c.n)])
    table('2015 landmark 持续Inflamm-GI与持续无Inflamm-GI的比较',['结局','原CCA HR','两期均排除已知CRP>10 HR','N','仅确认基线无癌 HR','N'],rows)
    fi=t['FI_incidence'];sl=t['FI_mixed_slopes'];rows=[]
    for name,sz in [('full',33),('no_cesd',27),('no_function',22),('neither',16)]:
        a=sel(fi,model=name,term='grp2');l=sel(sl,variant=name,term='grp2:time');rows.append([name,sz,f'{a.n}/{a.events}',eff(a),eff(l,digits=5)])
    table('去重叠FI：Inflamm-GI vs 无GI',['版本','条目','N/首达阈值事件','首次FI≥0.25 HR','连续FI每年斜率差'],rows)
    par('逐波从原始答题重建，完整33项在各年度的人级分数及缺失与主宽表一致；各简版沿用有效条目>80%才能计分，并重新界定基线风险集。原33项的移动能力体现在ADL转移条目中；删去全部ADL/IADL后的16项包含13项慢病、2项认知和1项自评健康，没有可独立保留的跨波移动项。连续模型使用随机截距、组×时间及按人聚类的稳健SE。越过阈值风险与连续恶化速度是不同估计目标，失访和死亡也会影响纵向斜率。')
    nco=t['NCO'];rows=[]
    for g,gr in [(base,1),(base,2),(four,1),(four,2),(four,3)]:
        h=mr('nco',g,gr);q=mr('nco',g,gr,'FG_upper')
        rows.append([g,gr,f'{int(h.n)}/{int(h.events)}',eff(h,'_cca'),eff(h),eff(q,'_cca'),eff(q)])
    table('负对照髋部骨折',['表型','组','MICE N/事件','CCA HR','MICE HR','CCA sHR','MICE sHR'],rows)
    par('493例为排癌前原队列首发髋部骨折。结果可用于发现明显偏倚；置信区间、衰弱、营养及用药与骨折的潜在关系限制其作为阴性检验的排除力。')
    nk=mr('nco',base,2);ns=mr('nco',base,2,'FG_upper')
    par(f'Inflamm-GI的髋部骨折MICE HR为{eff(nk)}，竞争死亡sHR为{eff(ns)}。区间仍容许有实际意义的效应。')
    ee=t['E_values'];rows=[]
    for g,gr,k in [(base,1,'death'),(base,2,'frailty'),(base,2,'iadl'),(four,1,'death'),(four,3,'frailty'),(four,3,'iadl'),(four,3,'adl'),(four,3,'cvd'),(land,2,'depression'),(land,2,'cvd'),(land,3,'frailty')]:
        a=sel(ee,analysis='CCA',model=g,term='grp'+str(gr),outcome=k);b=sel(ee,analysis='MICE',model=g,term=a.term,outcome=k)
        rows.append([g,gr,cn[k],f'{a.E_point_common:.3f} / {a.E_limit_common:.3f}',f'{b.E_point_common:.3f} / {b.E_limit_common:.3f}'])
    table('未测混杂敏感性',['暴露','组','结局','CCA E-value 点/近1界','MICE E-value 点/近1界'],rows)
    par('核心结局采用常见结局的HR→RR近似，保护效应先取倒数；区间跨1时界限E-value为1。工作簿并列罕见结局假设下的计算。E-value量化单一未测混杂与暴露、结局所需的关联强度，不校正选择偏倚及误分类。[EValue 方法文档](https://search.r-project.org/CRAN/refmans/EValue/html/evalues.HR.html)')
    fo=t['forest_subgroups'];r=fo[['model','outcome','interaction_p','interaction_BH_q']].drop_duplicates().sort_values('interaction_p').iloc[0]
    rows=[]
    for g,label in [('age60','<60 / ≥60'),('female','男 / 女'),('rural','城市 / 农村'),('ever_smoker','从未 / 曾或现吸烟'),('bmi24','BMI<24 / ≥24'),('arthritis','风湿或关节炎无 / 有')]:
        rows.append([label,*[pp(fo[(fo.model==g)&(fo.outcome==k)].interaction_p.iloc[0]) for k in ['death','frailty','iadl','cvd']]])
    table('按预设亚组的整体乘性交互P，统一采用CCA',['修饰变量（0 / 1）','死亡','衰弱','IADL','CVD'],rows)
    par(f'共24个二自由度交互检验；最小原始P={pp(r.interaction_p)}（{cn[r.outcome]}，{r.model}），对应BH q={pp(r.interaction_BH_q)}。分层HR、区间、人数及事件数见forest_subgroups，可直接绘图。')
    cov=t['W6_prevalence'];auc=t['W6_OOF_AUC'];rows=[]
    for k in ['uc','cd','any_ibd','ibd_diag']:
        for scope in ['all','nonproxy_visits','never_proxy_person']:
            a=sel(cov,scope=scope,outcome=k,year=2011);vs=[sel(auc,scope=scope,outcome=k,origin=o,model='joint_CBC') for o in ['proximal_2015','cumulative_mean']]
            def au(b):return f'{b.auc:.3f} [{b.lo:.3f}, {b.hi:.3f}]'
            rows.append([k,scope,f'{int(a.cases)}/{int(a.n)} ({a.rate*100:.2f}%, {100*a.lower:.2f}–{100*a.upper:.2f}%)',*[au(b) for b in vs]])
    table('Wave 6 自报、代理筛选与血检区分度',['结局','代理规则','基线组自报比例 [精确CI]','双期组2015 AUC','双期累积均值 AUC'],rows)
    par('nonproxy_visits仅去掉D代理标记为1的访谈；never_proxy_person剔除曾有该标记的个人，未标记者不能独立确认为本人。各规模型以2015年龄、性别、城乡、教育、吸烟调整，Firth Logistic；五折按人分层，区间为固定折外预测的DeLong区间，不含重新训练的不确定性。联合CBC含log-CRP、Hb、MCV、PLT；PHR另做单项与替代联合模型。累计值均要求双期实测。')
    wx=t['W6_symptom_OR'];rows=[]
    for k in ['diarrhea','indigestion','gastritis','antibiotic','constipation','malnutrition']:
        rows.append([k,*[eff(sel(wx,model=sc,outcome='any_ibd',term=k)) for sc in ['all','nonproxy_visits','never_proxy_person']]])
    table('同访谈共现：自报任一IBD的调整OR',['症状或用药','全部访谈','排除代理访谈','剔除曾代理者'],rows)
    pure=t['W6_purification'];blood=t['W6_pure_blood'];rows=[]
    for k in ['uc','any_ibd']:
        a=sel(pure,scope='all',outcome=k)
        for y in [2011,2015]:
            cr=sel(blood,scope='all',outcome=k,year=y,model='crp');an=sel(blood,scope='all',outcome=k,year=y,model='anemia')
            rows.append([k,f'{a.all_positive_visits_clean}/{a.positive}',y,cr.case_value,eff(cr),an.case_value,an.control_value,eff(an)])
    table('全部阳性访谈均未报胃炎且近月未用抗生素',['自报','保留/原阳性','血检年','候选CRP中位数/P25/P75','每单位log-CRP OR','候选贫血','对照贫血','贫血 OR'],rows)
    par('对照为从未自报IBD且同样满足排除条件者。多次访谈者另列“至少一次干净”的较宽口径。2015年严格筛选后的UC组及任一IBD组均出现贫血富集，不能概括为两期均无富集。病例少、比较多，这一选择后的关联不构成临床确诊证据。')
    rows=[]
    for k in list(cn)[:6]:
        def rr(nm):return sel(rev,model='revision_'+nm,outcome=k,method=method(k),term='grp2')
        def ss(nm):
            a=sel(sh,model=nm,outcome=k,term='grp2')
            return f'{a.percent_change:+.2f}% [{a.percent_lower:+.2f}, {a.percent_upper:+.2f}]'
        rows.append([cn[k],int(rr('raw').n),eff(rr('raw')),eff(rr('harm')),ss('total'),ss('up_shapley'),ss('down_shapley')])
    table('共同样本的MICE回填复核与两方向分解：Inflamm-GI',['结局','N','原始 HR','整合 HR','总偏移 [95% CI]','否→是贡献','是→否贡献'],rows)
    for outcome in ['frailty','cvd']:
        vals=[sel(sh,model=key,outcome=outcome,term='grp2').percent_change for key in ('total','up_shapley','down_shapley')]
        par(f'{cn[outcome]}的HR共上移{vals[0]:.2f}%。基线否→是和是→否分别贡献{vals[1]:+.2f}%与{vals[2]:+.2f}%，两种修订均推高点估计。')
    aa=sel(t['binary_GI_shift'],outcome='death',model='total')
    par(f'单用二元GI病史定义时，死亡HR由原始口径切换到整合口径的相对偏移为{aa.percent_change:+.2f}%（95% CI {aa.percent_lower:+.2f}%至{aa.percent_upper:+.2f}%）。该对比与炎症表型使用各自定义均可判的共同样本。')
    dc=t['revision_counts'];up=sel(dc,raw=0,harmonized=1);dn=sel(dc,raw=1,harmonized=0)
    par(f'全原问卷与整合共同ID中842人否→是（r1digestf=5）、964人是→否（r1digestf=6）。排癌后的研究队列分别有{up.n}、{dn.n}人，其中后续至少一波报告GI者分别为{up.later_positive}、{dn.later_positive}人。单方向替换、两方向同时替换均使用同一批人和同一份插补；贡献是两种替换次序在log-HR上的平均，百分比按乘法合成，区间使用按人的配对影响值与Rubin规则。后波信息确实改写基线；访后才报告疾病不足以区分真正新发、既病漏报与后来纠错，故无法把HR偏移全部归为不死时间偏倚。')
    r=sel(t['mi_diagnostics'].sort_values('classical_Rhat',ascending=False).head(1))
    if r.classical_Rhat>1.1:
        par(f'插补链混合需谨慎。最高R̂对应{int(r.year)}年{labels[r.variable]}（R̂={r.classical_Rhat:.3f}）；这是缺失值均值的短链诊断，不能据此宣布全部变量收敛。')
    par('完整未四舍五入结果、共同样本与分组计数、24项分层交互、各链诊断及所有预设替代口径见04_sensitivity_audit.xlsx与同名CSV。除另列BH q外，P均为双侧原始值。')
    return '\n'.join(lines)+'\n'

