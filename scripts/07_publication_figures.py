"""Build the publication package from validated read-only results. Run with python-sci."""
import sys, re, os, json, hashlib, shutil, subprocess, tempfile, importlib.util, csv
from pathlib import Path
from types import SimpleNamespace
from functools import lru_cache
from copy import deepcopy
from collections import Counter
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.ticker import NullFormatter
from PIL import Image
import pymupdf
from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
ROOT=Path(__file__).resolve().parents[1];R=ROOT/'results';T=R/'tables';M=ROOT/'manuscript'
WORK=ROOT/'.runtime'
PACK=ROOT/'submission_JCE_ready'; NH=R/'nhanes_benchmark/06c_nhanes_benchmark.xlsx'
MAIN=T/'Manuscript_Tables_PublicationReady.docx';SUP=T/'Supplementary_Tables.docx'
def load(name,fn):
    spec=importlib.util.spec_from_file_location(name,ROOT/'scripts'/fn)
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod);return mod
sys.dont_write_bytecode=True
old=load('fig05','05a_generate_publication_figures.py')
read=lru_cache(None)(old.read);one=old.one;sel=old.select;mi=old.mi
BASE,LM,FOUR=old.BASE,old.LM,old.FOUR
O=old.OUTCOMES;pv=old.fmtp
nh=pd.read_excel(NH,sheet_name=None)
red,blue,teal,orange,gray,ink,zebra='#B91C1C','#2563EB','#0F766E','#D97706','#64748B','#334155','#F6F8FA'
cols=[gray,blue,red];tc=[gray,blue,orange,red];tr=['Never','Remitted','New onset','Persistent']
plt.rcParams.update({'font.family':old.FONT,'font.size':8,'axes.linewidth':.65,'axes.edgecolor':ink,'text.color':ink,
'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none','axes.formatter.useoffset':False})
st=old.ST
names=['Figure_1_Cohort_Phenotype_Dissociation','Figure_2_Trajectories_CIF_Robustness','Figure_3_IBD_Instrument_Benchmark','Figure_4_Harmonized_Backfill_Bias','Figure_S1_Subgroup_Forest','Graphical_Abstract_JCE']
def ci(r):return f'{r.estimate:.2f} ({r.lower:.2f}–{r.upper:.2f})'
def ne(r):return f'{r.n:,.0f} / {r.events:,.0f}'
def record(est,lo=np.nan,hi=np.nan):return SimpleNamespace(estimate=est,lower=lo,upper=hi)
def nrow(sheet,domain,**matches):return one(nh[sheet],domain=domain,**matches)
class Page(old.Canvas):
    def __init__(self,h):super().__init__(h,7.2)
    def heading(self,y,letter,title,x=.12):
        self.txt(x,y,letter,fontsize=11,weight='bold');self.txt(x+.25,y,title,fontsize=9.7,weight='bold')
    def note(self,x,y,t,**kw):
        if t[-1:] in ('●','◆','■'):t=t[-1]+' '+t[:-1].strip()
        self.txt(x,y,t,fontsize=kw.pop('fontsize',7.6),**kw)
    def save(self,i):
        name=names[i];self.fig.canvas.draw()
        for ext in ['svg','pdf','png']:
            self.fig.savefig(FO / (name+'.'+ext),dpi=300)
        plt.close(self.fig)
def numbers(c,x,y,s,**kw):c.note(x,y,s,fontsize=7.65,**kw)
def tableplot(c,y,h,labels,series,left,right,plot=(2.28,2.0),x0=.10,x1=7.12,ref=1,
              xlabel='Hazard ratio',log=False,ticks=None,xlim=None,lines=(),band=None):
    """Every cell and marker shares the same row-center transform."""
    n=len(labels);step=h/n
    bg=c.ax(x0,y,x1-x0,h);bg.axis('off')
    for i in range(n):
        if i%2==0:bg.add_patch(Rectangle((0,1-(i+1)/n),1,1/n,transform=bg.transAxes,fc=zebra,ec='none'))
    for i in lines:bg.axhline(1-i/n,color=gray,lw=.55,ls='--')
    a=c.ax(plot[0],y,plot[1],h);a.patch.set_alpha(0);a.spines['left'].set_visible(False);a.set_yticks([])
    if log:a.set_xscale('log');a.xaxis.set_minor_formatter(NullFormatter())
    if ref is not None:a.axvline(ref,color=gray,ls='--',lw=.65)
    if band:a.axvspan(*band,color=red,alpha=.07)
    for j,(rows,color,mk) in enumerate(series):
        for i,r in enumerate(rows):
            if r is None:continue
            yy=i+(j-(len(series)-1)/2)*(.24 if len(series)<3 else .23)
            col=color[i] if isinstance(color,list) else color
            if np.isfinite(r.lower):a.plot([r.lower,r.upper],[yy,yy],lw=1.1,color=col,solid_capstyle='round')
            a.plot(r.estimate,yy,mk,color=col,ms=4,mew=.3)
    a.set_ylim(n-.5,-.5)
    if xlim:a.set_xlim(xlim)
    if ticks:a.set_xticks(ticks,[f'{v:g}' for v in ticks])
    a.tick_params(axis='x',labelsize=7.5);a.set_xlabel(xlabel,fontsize=7.7,labelpad=1)
    for x,heading,values in left+right:
        c.note(x,y-.12,heading,weight='bold')
        for i,val in enumerate(values):
            numbers(c,x,y+(i+.5)*step,val)
    return a
def endpoint(c,y,h,model):
    ks=list(O); js=[1,2] if model==BASE else [1,2,3];cs=[blue,red] if model==BASE else tc[1:]
    rows=[[mi(model,j,k) for k in ks] for j in js];focus=rows[-1]
    tag='Inflamm-GI' if model==BASE else 'Persistent'
    tableplot(c,y,h,ks,list(zip(rows,cs,['o','D'] if model==BASE else ['o','s','D'])),
     [(.14,'Endpoint',[O[k] for k in ks]),(1.38,'N / events',[ne(v) for v in focus])],
     [(4.48,tag+' HR (95% CI)',[ci(v) for v in focus]),(6.53,'P',[pv(v.p) for v in focus])],plot=(2.66,1.57))
def fig1():
    c=Page(10.35);c.heading(.19,'A','Six survey waves and two blood collections')
    yrs=[2011,2013,2015,2018,2020,'2021–23'];x=np.linspace(.63,6.56,6)
    a=c.ax(.18,.41,6.84,.86);a.set(xlim=(0,7.2),ylim=(0,1));a.axis('off')
    a.plot(x,[.62]*6,color=gray,lw=1)
    for i,(xx,year) in enumerate(zip(x,yrs)):
        a.plot(xx,.62,'o',ms=6,color=red if i in (0,2) else gray)
        a.text(xx,.82,str(year),ha='center',weight='bold');a.text(xx,.35,['Blood','Wave 2','Blood','Wave 4','Wave 5','QU011'][i],ha='center')
    a.annotate('',(x[0],.08),(x[3],.08),arrowprops=dict(arrowstyle='->',color=orange))
    c.note(.35,1.34,'Harmonized retrospective revision',color=orange);c.note(4.01,1.34,'External benchmark: NHANES 2009–2010',color=teal)
    def box(x,y,w,t,k,col):
        ax=c.ax(x,y,w,.45);ax.axis('off');ax.add_patch(Rectangle((0,0),1,1,fc=zebra,ec='#D4DAE0',lw=.5))
        ax.add_patch(Rectangle((0,0),.022,1,fc=col));ax.text(.065,.68,t,fontsize=7.6);ax.text(.065,.15,f'{k:,}',weight='bold')
    f=read('04_flow').set_index('year')
    for x,t,k,col in [(.15,'Demographics + blood',st['start_demography_blood'],gray),(2.55,'Age-eligible baseline',st['baseline'],gray),(4.95,'No known baseline cancer',st['after_excluding_known_cancer'],red)]:box(x,1.52,2.1,t,k,col)
    c.note(2.34,1.75,'→');c.note(4.74,1.75,'→')
    c.note(.28,2.12,f"Excluded: age/interview missing, {st['excluded_age_or_interview']}; age <45, {st['excluded_age_lt45']}; known cancer, {st['cancer_positive']}.")
    # The exclusion branch leaves the intake node; both bottom groups originate in the eligible population.
    c.fig.add_artist(plt.Line2D([.19/c.w,.19/c.w,.25/c.w],[1-1.97/c.h,1-2.12/c.h,1-2.12/c.h],transform=c.fig.transFigure,color=gray,lw=.65))
    c.note(4.74,2.51,'→')
    box(.15,2.28,2.1,'Baseline phenotype classified',int(f.loc[2011,'typed']),red)
    box(2.55,2.28,2.1,'Paired blood, no known cancer',st['paired_after_excluding_known_cancer'],blue)
    box(4.95,2.28,2.1,'Trajectory classified',int(f.loc[2015,'typed']),blue)
    d=pd.read_parquet(ROOT/'data_derived/charls_gi_inflamm_master.parquet',columns=['flag_main_analysis','flag_w6_observed'])
    c.note(.15,2.82,f"Mortality MICE: {int(f.loc[2011,'mi_time_valid']):,} baseline / {int(f.loc[2015,'mi_time_valid']):,} landmark. Wave 6 observed after cancer exclusion: {int(d.loc[d.flag_main_analysis,'flag_w6_observed'].sum()):,}.")
    c.heading(3.02,'B','Blood distributions by contemporaneous phenotype')
    for i,t in enumerate(['No GI','Non-Inflamm GI','Inflamm-GI']):c.note(.68+i*2.18,3.22,t,color=cols[i],weight='bold')
    for i,key in enumerate(['crp','hb']):
        a=c.ax(.68+3.52*i,3.44,2.7,1.04)
        for j,yr in enumerate([2011,2015]):
            for g in range(3):
                z=sel(read('05_phenotype_density'),year=yr,group=g,marker=key);q=one(read('05_phenotype_quantiles'),year=yr,group=g,marker=key);p=4*j+g
                a.fill_betweenx(z.value,p,p+.70*z.width,color=cols[g],alpha=.58,lw=0)
                a.plot([p,p],[q.p25,q.p75],lw=3,color=cols[g]);a.plot(p,q['median'],'o',ms=3.2,mfc='white',mec=cols[g],mew=.7)
        a.set_xticks([1,5],['2011','2015']);a.set_ylabel(['hs-CRP (mg/L)','Hemoglobin (g/dL)'][i])
        if not i:old.decimal_log_axis(a,[.1,1,10,30],['0.1','1','10','30'],'crp')
        else:
            a.axhspan(12,13,color=gray,alpha=.12,zorder=-1)
            for v in (12,13):a.axhline(v,color=gray,ls=':',lw=.6)
    c.note(.15,4.91,'Density: P1–P99. Thick bars: IQR. White dots: median. WHO cutoffs: women 12, men 13 g/dL.')
    c.heading(5.23,'C','Baseline digestive phenotype and 12-year outcomes')
    c.note(.15,5.49,'Non-Inflamm GI  ●',color=blue);c.note(1.68,5.49,'Inflamm-GI  ◆',color=red);c.note(3.03,5.49,'Reference: no GI. MICE Model 3.')
    endpoint(c,5.85,1.12,BASE)
    c.heading(7.56,'D','Mortality and frailty across three exposure definitions')
    c.note(.14,7.83,'Mortality  ●',color=gray);c.note(1.34,7.83,'Frailty  ◆',color=red)
    labels=['G1 · inflammation/anemia','G2 · GI alone','G3 · both','GI · neither marker','GI · high CRP only','GI · anemia only','GI · both markers','Persistent vs. never']
    rr=[[mi(FOUR,j,k) for j in [1,2,3]]+[one(read('04_MI_components'),model='components',outcome=k,term=f'grp{j}') for j in range(1,5)]+[mi(LM,3,k)] for k in ['death','frailty']]
    tableplot(c,8.22,1.49,labels,[(rr[0],gray,'o'),(rr[1],red,'D')],[(.14,'Contrast',labels)],[(3.96,'Mortality HR (95% CI)',[ci(v) for v in rr[0]]),(5.62,'Frailty HR (95% CI)',[ci(v) for v in rr[1]])],plot=(2.03,1.72),lines=[3,7])
    c.note(.14,10.20,'Rows 1–3: factorial vs. G0. Rows 4–7: GI components vs. no GI. Final row: paired-blood landmark.')
    c.save(0)
def landmark():
    d=pd.read_parquet(ROOT/'data_derived/charls_gi_inflamm_master.parquet')
    d=d[d.flag_main_analysis & d.flag_paired_blood.eq(1) & d.gi_trajectory.notna()]
    t0=d.visit_lower_2015;prefix='lm_inc_frailty_'
    L=(d[prefix+'t_left']-t0).clip(lower=0);u=d[prefix+'t_right']-t0;e=d[prefix+'event']
    dead=d.death_event.eq(1);dr=d.death_t_right-t0
    valid=(e.eq(0)&L.gt(0))|(e.eq(1)&u.gt(L))|(e.eq(0)&dead&dr.gt(0))
    ix=valid & d[prefix+'baseline_prevalent'].eq(0) & d.death_time_conflict.eq(0)
    t=L.where(~dead,dr).where(~e.eq(1),u).round(7)
    risk=[[int((ix & d.gi_trajectory.eq(g) & t.ge(j)).sum()) for j in [0,2,4,6,8]] for g in range(4)]
    return risk,(d.hb_2015-d.sex_2015.map({1:13,2:12})).dropna().astype(float)

def fig2():
    c=Page(10.76);c.heading(.18,'A','Aging outcomes after the 2015 landmark')
    for i in range(3):c.note(.17+1.32*i,.47,tr[i+1]+'  '+['●','■','◆'][i],color=tc[i+1])
    c.note(4.35,.47,'Reference: never Inflamm-GI.')
    endpoint(c,.88,1.16,LM)
    c.heading(2.62,'B','Eight-year frailty incidence and sex-centered hemoglobin')
    curves=read('04_MI_landmark_CIF');hb=read('04_MI_centered_Hb_RCS');risk,dist=landmark()
    c.note(.16,2.95,'Adjusted CIF · unadjusted Gray P '+pv(curves.gray_p.iloc[0]),weight='bold')
    c.note(3.95,2.95,'Hemoglobin and the hazard of each outcome',weight='bold')
    a=c.ax(.94,3.20,1.58,1.23);a.set(xlim=(0,8),ylim=(0,54),ylabel='Frailty CIF (%)');a.set_xticks([0,2,4,6,8])
    curves8=[]
    for j in range(4):
        z=sel(curves,group=j).sort_values('time');q=z.iloc[-1];assert q.time==8 and [risk[j][0],risk[j][-1]]==[q.n,q.at_risk_8],(j,risk[j],q)
        a.step(z.time,100*z.CIF,where='post',color=tc[j],lw=1.35)
        pc=100*q.CIF;curves8.append(pc);delta=pc-curves8[0]
        yp=2.99+(3-j)*.30
        c.note(2.60,yp+.26,f'{pc:.1f}%'+(f' (+{delta:.1f} pp)' if j else ''),color=tc[j])
        a.annotate('',xy=(8,pc),xytext=(2.57/7.2,1-(yp+.26)/c.h),textcoords=c.fig.transFigure,arrowprops=dict(arrowstyle='-',lw=.55,color=tc[j]),annotation_clip=False)
    c.note(.13,4.565,'Years',weight='bold')
    c.note(.13,4.89,'Number at risk',weight='bold')
    # Numeric columns align to the ticks via the same data-to-figure transformation.
    for j,group in enumerate(tr):
        y=5.08+j*.21
        c.note(.10,y,group,color=tc[j]); 
        for k,v in enumerate(risk[j]):c.note(.94+1.58*k/4,y,f'{v:,}',ha='center')
    a=c.ax(4.11,3.20,2.73,1.23);axhist=a.twinx();axhist.set_yticks([]);axhist.spines[:].set_visible(False)
    zmin,zmax=hb.value.min(),hb.value.max()
    hist,edges=np.histogram(dist,bins=26,range=(zmin,zmax))
    axhist.bar(edges[:-1],hist,width=np.diff(edges),align='edge',color=gray,alpha=.19);axhist.set_ylim(0,hist.max()*4.3)
    a.axhline(1,color=gray,lw=.65,ls=':');a.axvline(0,color=gray,lw=.65,ls=':')
    for k,color in [('death',gray),('frailty',red)]:
        z=sel(hb,outcome=k);a.plot(z.value,z.estimate,color=color);a.fill_between(z.value,z.lower,z.upper,color=color,alpha=.12)
    old.decimal_log_axis(a,[.5,.8,1,1.5,2],['0.5','0.8','1.0','1.5','2.0'],'hb')
    a.set(xlim=(zmin,zmax),ylabel='HR (95% CI)',xlabel='2015 Hb − WHO cutoff (g/dL)')
    for i,k in enumerate(['death','frailty']):
        v=one(read('04_MI_centered_Hb_tests'),outcome=k)
        c.note(3.79,4.99+i*.24,f'{O[k]}: overall P {pv(v.p_overall)}, nonlinear P {pv(v.p_nonlinear)}',color=[gray,red][i])
    c.note(3.79,5.51,'Gray bars: paired cohort Hb distribution.')
    c.note(.14,5.97,'Risk sets are observed counts. CIFs are marginally standardized; pp = percentage points.')
    c.heading(6.32,'C','Covariate balance');c.heading(6.32,'D','Frailty sensitivity estimates',x=3.18)
    bal=read('03_iptw_balance').groupby('variable')[['before','after']].agg(lambda s:s.abs().max()).sort_values('before')
    c.note(.16,6.61,f'Maximum |SMD|    {bal.before.max():.3f} → {bal.after.max():.3f}',color=blue,weight='bold')
    c.fig.texts[-1].set_bbox(dict(boxstyle='round,pad=0.25',fc='#EFF6FF',ec='none'));c.note(.16,6.83,'Before ●',color=gray);c.note(1.15,6.83,'After ◆',color=blue)
    a=c.ax(1.31,7.08,1.55,3.08);a.axvspan(.1,bal.before.max()*1.09,color=red,alpha=.055)
    labels={'age10':'Age','female':'Female','rural':'Rural','nonag_hukou':'Nonfarm hukou','education2':'Secondary ed.','education3':'Tertiary ed.','log_cons':'Consumption','smoke1':'Former smoker','smoke2':'Current smoker','drink':'Alcohol','bmi5':'BMI'}
    a.set_yticks(range(len(bal)),[labels.get(k,k.capitalize()) for k in bal.index],fontsize=7.5);a.tick_params(axis='y',length=0)
    for i,r in enumerate(bal.itertuples()):a.plot([r.before,r.after],[i,i],color='#CBD5E1',lw=.65)
    a.scatter(bal.before,range(len(bal)),s=9,c=gray);a.scatter(bal.after,range(len(bal)),s=9,c=blue,marker='D');a.axvline(.1,ls=':',color=red,lw=.7)
    a.set_xlabel('Maximum pairwise |SMD|');a.set_ylim(-.55,len(bal)-.45)
    main=mi(BASE,2,'frailty');r=[main,one(old.SC,model='main_CCA',term='grp2',outcome='frailty'),mi(BASE,2,'frailty','FG_upper'),one(read('03_iptw_effects'),model='IPTW/frailty/Weibull',term='grp2')]
    labels=['MICE primary','Complete cases','Fine–Gray (sHR)','IPTW']
    for model,label in [('strict','Clinical cutoff'),('treated_GI_only','Treated GI'),('no_high_CRP','CRP ≤10'),('cancer_confirmed_negative','Cancer negative'),('W2_lag','Wave 2 lag'),('blood_weight_PSU','Blood weighted')]:
        r.append(one(old.SC,model=model,term='grp2',outcome='frailty'));labels.append(label)
    for model in ['no_function','neither']:
        r.append(one(read('04_MI_FI_incidence'),model=model,term='grp2'));labels.append(f"FI, {one(read('04_FI_items'),variant=model,year=2011)['items']} items")
    r.append(mi(BASE,2,'nco'));labels.append('Hip fracture')
    v=one(read('04_E_values'),model=BASE,outcome='frailty',analysis='MICE',term='grp2')
    c.note(3.24,6.65,f'E-value {v.E_point_common:.2f} (CI limit {v.E_limit_common:.2f})')
    tableplot(c,7.11,3.02,labels,[(r,[red]+[gray]*(len(r)-1),'o')],[(3.23,'Specification',labels)],[(5.74,'HR (95% CI)',[ci(q) for q in r])],plot=(4.57,.96),x0=3.19,lines=[len(r)-1],band=(main.lower,main.upper),ticks=[1,1.5,2],xlabel='HR or sHR')
    c.save(1)
def benchmarks():
    chars=read('04_W6_prevalence')
    counts=[one(chars,scope='all',year=2011,outcome=k) for k in ['uc','cd']]
    cratio=(counts[0].cases/counts[0].n)/(counts[1].cases/counts[1].n)
    ratios=[nrow('A_subtype_ratio',age,group='UC',method='Interview Taylor',denominator='Each item valid') for age in ['45-69','20-69']]
    cd=one(read('04_W6_OR'),model='joint_CBC',term='logCRP',scope='all',origin='cumulative_mean',outcome='cd')
    odds=[nrow('B_adjusted_OR',age,predictor='logCRP',variable='CD',method=method) for age,method in [('45-69','MEC svyglm'),('45-69','Unweighted Firth'),('20-69','MEC svyglm')]]
    return cratio,ratios,cd,odds
def fig3():
    c=Page(8.85);c.heading(.20,'A','Bowel symptoms and recent antibiotic use')
    sx=read('04_W6_symptom_OR');keys=['gastritis','diarrhea','indigestion','antibiotic','constipation']
    r=[one(sx,model='all',outcome='any_ibd',term=k) for k in keys]
    r += [nrow('C_adjusted_OR','45-69',predictor='IBD',variable=k,method='MEC svyglm') for k in ['diarrhea_stool','constipation_freq','constipation_stool','systemic_antibiotic' if 'systemic_antibiotic' in nh['C_adjusted_OR'].variable.values else 'antibiotics']]
    labs=['Gastritis','Diarrhea','Indigestion','Antibiotic use','Constipation','Usual loose stool','Frequent constipation','Usual hard stool','Systemic antibiotic use']
    c.note(.14,.47,'CHARLS: any IBD, Wave 6',color=red,weight='bold');c.note(3.42,.47,'NHANES: any IBD, ages 45–69',color=teal,weight='bold')
    tableplot(c,.91,1.74,labs,[(r,[red]*5+[teal]*4,'o')],[(.14,'Survey',['CHARLS']*5+['NHANES']*4),(1.05,'Co-report',labs)],[(4.98,'aOR (95% CI)',[ci(v) for v in r]),(6.57,'P',[pv(v.p) for v in r])],plot=(2.98,1.73),log=True,ticks=[.1,1,10],lines=[5],xlabel='Adjusted odds ratio')
    c.heading(3.22,'B','Subtype ratio, CRP association, and discrimination')
    raw,rat,cd,odds=benchmarks()
    def mini(x,title,labels,rows,ref,log,ticks,prec=2):
        c.note(x,3.56,title,weight='bold')
        a=c.ax(x+.65,3.91,1.49,1.12);a.set_yticks(range(len(rows)),labels,fontsize=7.5);a.tick_params(axis='y',length=0,pad=2)
        if log:a.set_xscale('log');a.xaxis.set_minor_formatter(NullFormatter())
        a.axvline(ref,ls=':',color=gray,lw=.7)
        for i,v in enumerate(rows):
            color=red if labels[i].startswith('CH') else teal
            if np.isfinite(v.lower):a.plot([v.lower,v.upper],[i,i],color=color,lw=.95)
            a.plot(v.estimate,i,'D' if color==red else 'o',color=color,ms=4)
        a.set_ylim(len(rows)-.5,-.5);a.set_xticks(ticks,[f'{v:g}' for v in ticks]);a.tick_params(labelsize=7.5)
    mini(.14,'UC:CD prevalence ratio',['CH','US 45–69','US 20–69'],[record(raw)]+rat,1,True,[.5,1,3,9])
    mini(2.48,'CD per log-CRP unit',['CH joint','US 45–69','US Firth','US 20–69'],[cd]+odds,1,True,[.5,1,2,5])
    au=sel(nh['CHARLS_reference'],metric='Table 4A joint CBC AUC')
    ref_auc=[nrow('B_AUC',age,group=k) for age in ['45-69','20-69'] for k in ['UC','IBD']]
    mini(4.84,'Five-fold out-of-fold AUC',['CH min','CH max','US UC¹','US IBD¹','US UC²','US IBD²'],[au.loc[au.estimate.idxmin()],au.loc[au.estimate.idxmax()]]+ref_auc,.5,False,[.4,.5,.6,.7,.8])
    c.note(.14,5.43,f'CHARLS  {raw:.2f}:1',color=red)
    for i,v in enumerate(rat):c.note(.14,5.66+.21*i,f'US  {ci(v)}',color=teal)
    c.note(2.48,5.43,f'CH  {ci(cd)}, P {pv(cd.p)}',color=red)
    for i,v in enumerate(odds):c.note(2.48,5.66+i*.21,f'US  {ci(v)}, P {pv(v.p)}',color=teal)
    c.note(4.84,5.43,f'CH  {au.estimate.min():.3f}–{au.estimate.max():.3f}',color=red)
    for i in range(2):c.note(4.84,5.66+i*.21,f'US {"¹²"[i]}  {ref_auc[i*2].estimate:.3f} UC / {ref_auc[2*i+1].estimate:.3f} IBD',color=teal)
    c.note(.14,6.34,'CH = CHARLS; US = NHANES. ¹ Ages 45–69. ² Ages 20–69. US odds ratios are survey weighted except Firth.')
    c.heading(6.69,'C','Exploratory screen for UC without gastritis or recent antibiotic use')
    q=read('05_uc_blood_comparison');stages=['Unscreened','Screened']
    for i,metric in enumerate(['crp','anemia']):
        x=.66+i*3.53;a=c.ax(x,7.12,2.65,.84)
        for group,color in [('Control',gray),('UC',red)]:
            vv=[one(q,screen=s,group=group) for s in stages];vals=[z['median'] if i==0 else 100*z.anemia/z.n_anemia for z in vv]
            a.plot([0,1],vals,color=color,marker='o',ms=4)
            if i==0:a.vlines([0,1],[z.q1 for z in vv],[z.q3 for z in vv],color=color,lw=1)
            a.text(1.07,vals[-1],f'{vals[-1]:.{1 if i else 2}f}'+('%' if i else ''),color=color,va='center',fontsize=7.5)
            if group=='UC':a.annotate(f'{vals[0]:.{1 if i else 2}f}'+('%' if i else ''),(0,vals[0]),xytext=(-4,4),textcoords='offset points',ha='right',color=color)
        if metric == 'anemia':
            # Leave clearance for the endpoint percentages at both axes in print.
            a.margins(y=.22)
            a.set_xlim(-.39, 1.43)
            a.set_yticks([20, 30, 40])
        else:
            a.set_xlim(-.25, 1.43)
        a.set_ylabel(['hs-CRP (mg/L)','WHO anemia (%)'][i]);a.set_xticks([0,1],[f'{s} ({one(q,screen=s,group="UC").people})' for s in stages],fontsize=7.5)
        m=one(read('04_W6_pure_blood'),model=metric,scope='all',outcome='uc',year=2015)
        c.note(.14+i*3.52,8.36,f'2015 {["log-CRP","anemia"][i]} aOR {ci(m)}, P {pv(m.p)}',color=red)
    z=one(q,screen='Screened',group='UC')
    c.note(.14,8.66,f'Exploratory: {z.anemia}/{z.n_anemia} screened UC respondents with Hb had anemia. Gray = no IBD; red = UC.')
    c.save(2)

def revisions(k):
    args=dict(outcome=k,method=old.primary(k),term='grp2')
    r,h=[one(read('04_revision_MICE'),model='revision_'+m,**args) for m in ['raw','harm']]
    ss=[one(read('04_revision_shift'),model=m,**args) for m in ['total','up_shapley','down_shapley']]
    return r,h,*ss
def fig4():
    c=Page(5.81);ks=list(O);labs=list(O.values());v=[revisions(k) for k in ks]
    c.heading(.20,'A','Change in the Inflamm-GI hazard ratio after retrospective revision')
    c.note(.15,.50,'Same participants and adjustment set; arrow points from prospective to revised estimate.')
    a=tableplot(c,.95,1.27,labs,[],[(.14,'Outcome',labs)],[(3.93,'Prospective HR',[f'{q[0].estimate:.2f}' for q in v]),(5.13,'Harmonized HR',[f'{q[1].estimate:.2f}' for q in v]),(6.39,'Shift',[f'{q[2].percent_change:+.1f}%' for q in v])],plot=(1.49,2.22))
    low=min(min(q[0].estimate,q[1].estimate) for q in v);hi=max(max(q[0].estimate,q[1].estimate) for q in v)
    a.set_xlim(low-.12,hi+.10)
    for i,q in enumerate(v):
        if q[2].percent_lower>0 or q[2].percent_upper<0:
            badge=next(t for t in c.fig.texts if t.get_text()==f'{q[2].percent_change:+.1f}%' and abs(t.get_position()[0]-6.39/c.w)<.001)
            badge.set_weight('bold');badge.set_color('#92400E');badge.set_bbox(dict(boxstyle='round,pad=0.22',fc='#FFF3D6',ec='none'))
    for i,(r,h,*_) in enumerate(v):
        a.plot(r.estimate,i,'o',color=gray,ms=4)
        a.annotate('',xy=(h.estimate,i),xytext=(r.estimate,i),arrowprops=dict(arrowstyle='-|>',lw=1.4,color=orange,shrinkA=0,shrinkB=0))
    c.heading(2.83,'B','Contributions from the two directions of revision')
    cnt=read('04_revision_counts')
    counts=[one(cnt,raw=i,harmonized=1-i).n for i in (0,1)]
    c.note(.15,3.12,f'No → yes · flag 5 · {counts[0]:,} people',color=orange,weight='bold')
    c.note(3.73,3.12,f'Yes → no · flag 6 · {counts[1]:,} people',color=gray,weight='bold')
    rr=[[record(q[j].percent_change,q[j].percent_lower,q[j].percent_upper) for q in v] for j in (3,4)]
    def fmt(z):return f'{z.estimate:+.1f} ({z.lower:+.1f} to {z.upper:+.1f})'
    a=tableplot(c,3.61,1.49,labs,[(rr[0],orange,'o'),(rr[1],gray,'s')],[(.14,'Outcome',labs)],[(3.55,'No → yes, % (95% CI)',[fmt(z) for z in rr[0]]),(5.39,'Yes → no, % (95% CI)',[fmt(z) for z in rr[1]])],plot=(1.42,1.94),ref=0,xlabel='HR change (%)')
    a.axvspan(0,a.get_xlim()[1],color=orange,alpha=.08,zorder=-1)
    c.note(.15,5.67,'Order-averaged contributions add on the log-HR scale.')
    c.save(3)
def figs():
    c=Page(7.40);d=read('04_MI_subgroups')
    for j,k in enumerate(['frailty','iadl']):
        y=.19+j*3.50;c.heading(y,'AB'[j],'Incident '+('frailty' if k=='frailty' else 'IADL disability')+' by prespecified subgroup')
        rr=[];labels=[];pq=[]
        for s,(label,l1,l2) in old.STRATA.items():
            for lev in [0,1]:
                v=one(d,model=s,term='grp2',outcome=k,level=lev);rr.append(v);labels.append(label+' · '+[l1,l2][lev] if not lev else l2)
                pq.append(f'{pv(v.interaction_p)} / {pv(v.interaction_BH_q)}' if not lev else '')
        tableplot(c,y+.53,2.32,labels,[(rr,red,'D')],[(.13,'Subgroup',labels),(1.72,'N / events',[ne(z) for z in rr])],[(4.29,'HR (95% CI)',[ci(z) for z in rr]),(5.92,'Interaction P / BH q',pq)],plot=(2.92,1.14))
    c.note(.14,7.18,'Inflamm-GI vs. no GI; MICE Model 3. Counts are rounded imputation means. BH adjustment covers 24 tests.')
    c.save(4)
def graphic():
    c=Page(7.2*7/16);c.note(.17,.25,'CHARLS  /  NHANES',color=gray,weight='bold')
    c.txt(.17,.59,'Digestive phenotypes, aging risks, and measurement validity',fontsize=13,weight='bold')
    ratio,rat,cd,odds=benchmarks()
    blocks=[('Mortality vs. frailty',red,[('Isolated inflammation / anemia',f'Mortality HR {mi(FOUR,1,"death").estimate:.2f} vs. G0'),('Inflamm-GI',f'Frailty HR {mi(BASE,2,"frailty").estimate:.2f} vs. no GI'),('Persistent Inflamm-GI',f'Frailty HR {mi(LM,3,"frailty").estimate:.2f} vs. never')]),
            ('External IBD survey comparison',teal,[('UC:CD prevalence ratio',f'{ratio:.2f} CHARLS  /  {rat[0].estimate:.2f} US'),('CD per log-CRP unit',f'aOR {cd.estimate:.2f} CH  /  {odds[0].estimate:.2f} US'),('NHANES comparator','Ages 45–69; self-reports')]),
            ('Retrospective baseline revision',orange,[(O[k],f'{revisions(k)[2].percent_change:+.1f}% HR shift') for k in ('frailty','adl','cvd')])]
    for i,(title,col,rows) in enumerate(blocks):
        x=.16+i*2.36;a=c.ax(x,.89,2.23,.035);a.axis('off');a.add_patch(Rectangle((0,0),1,1,fc=col))
        c.note(x,1.12,title,weight='bold',color=col,fontsize=9)
        for j,(l,val) in enumerate(rows):
            c.note(x,1.47+j*.48,l,color=gray);c.note(x,1.65+j*.48,val,weight='bold',fontsize=8.5)
    # Three small effect displays share their column with the corresponding numerical labels.
    mini_axis=lambda x:c.ax(x,2.76,2.15,.09)
    for x,vals,ref,col in [(0.19,[mi(FOUR,1,'death').estimate,mi(BASE,2,'frailty').estimate,mi(LM,3,'frailty').estimate],1,red),
                           (2.56,[cd.estimate,odds[0].estimate],1,teal),
                           (4.91,[revisions(k)[2].percent_change for k in ('frailty','adl','cvd')],0,orange)]:
        a=mini_axis(x);a.set_axis_off();a.set_xlim(min(min(vals),ref)-.04,max(vals)*1.1);a.set_ylim(0,1)
        a.plot([ref,max(vals)],[.5,.5],color=gray,lw=.7);a.plot([ref,ref],[.1,.9],color=gray,lw=.8)
        for j,val in enumerate(vals):
            a.plot(val,.5,'D' if j==0 else 'o',ms=3.6,color=red if col==teal and j==0 else col)
    c.note(.16,2.98,'Prospective biomarkers and follow-up in CHARLS; cross-sectional instrument comparison in NHANES.')
    c.save(5)
    f=FO/(names[5]+'.png')
    with Image.open(f) as source:
        im=source.convert('RGB');im.thumbnail((1328,531),Image.Resampling.LANCZOS)
        out=Image.new('RGB',(1328,531),'white');out.paste(im,((1328-im.width)//2,(531-im.height)//2))
        out.save(f,dpi=(300,300))

def figcheck():
    for name in names:
        pdf=FO/(name+'.pdf');doc=pymupdf.open(pdf);p=doc[0];assert len(doc)==1 and abs(p.rect.width-7.2*72)<.01
        assert all(z[2] not in ['Type3','Type 3'] for z in p.get_fonts())
        words=p.get_text('words');s=p.get_text()
        assert not re.search(r'\b(haemoglobin|anaemia|diarrhoea|standardised)\b',s,re.I)
        for i,w in enumerate(words):
            b=pymupdf.Rect(w[:4]);assert p.rect.contains(b),(name,w)
            for v in words[:i]:
                if w[5:7]==v[5:7]:continue
                bb=pymupdf.Rect(v[:4]);assert (b&bb).get_area()<=.19*min(b.get_area(),bb.get_area()),(name,w[4],v[4])
        assert '<text' in (FO/(name+'.svg')).read_text()
        with Image.open(FO/(name+'.png')) as im:
            assert abs(im.info['dpi'][0]-300)<1
            if name==names[-1]:assert im.size==(1328,531)


if __name__=='__main__':
    FO=R/'figures_v2';FO.mkdir(exist_ok=True)
    for draw in (fig1,fig2,fig3,fig4,figs,graphic):draw()
    figcheck()
