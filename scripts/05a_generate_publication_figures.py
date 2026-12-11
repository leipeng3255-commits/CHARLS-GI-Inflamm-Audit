"""Create editable CHARLS figures from the audited tables and reproducible aggregate inputs."""
from pathlib import Path
import json, tempfile, subprocess, warnings, re, argparse
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch
from matplotlib import font_manager
from xml.etree import ElementTree as ET
import pymupdf as fitz
from PIL import Image

ROOT=Path(__file__).resolve().parents[1]
T=ROOT/'results/tables'; OUT=ROOT/'results/figures'
ST=json.loads((ROOT/'audit/strobe_flow_counts.json').read_text())
def read(name): return pd.read_csv(T/(name+'.csv'),float_precision='round_trip')
def select(d,**kw):
    for k,v in kw.items(): d=d[d[k].eq(v)]
    return d
def one(d,**kw):
    z=select(d,**kw)
    if len(z)!=1: raise ValueError((kw,len(z)))
    return z.iloc[0]
BASE='gi_pheno_main_2011'; FOUR='four_2011'; LM='gi_trajectory'
OUTCOMES={'death':'Mortality','frailty':'Frailty','adl':'ADL disability','iadl':'IADL disability','cvd':'CVD','depression':'Depression'}
primary=lambda o:'cloglog' if o=='death' else 'Weibull'
MI=read('04_mi_vs_CCA'); SC=read('04_sensitivity_HR')
def mi(g,j,o,method=None):return one(MI,model=g,term=f'grp{j}',outcome=o,method=method or primary(o))
def fmtp(v):return '<0.001' if v<.001 else f'{v:.3f}'
def ratio(r):return f'{r.estimate:.2f} ({r.lower:.2f}–{r.upper:.2f})'
NAVY='#1B4F72';BLUE='#2E86A2';RED='#AE463A';GOLD='#AC711D';GRAY='#647781'
COL=[GRAY,BLUE,RED]
FONT=next(x for x in ['Arial','Helvetica'] if any(v.name==x for v in font_manager.fontManager.ttflist))
mpl.rcParams.update({'font.family':FONT,'pdf.fonttype':42,'svg.fonttype':'none','font.size':8,'axes.titlesize':9,
 'axes.labelsize':8,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'axes.spines.top':False,
 'axes.spines.right':False,'axes.edgecolor':'#85939a','axes.linewidth':.55,'xtick.major.size':2.5,'ytick.major.size':2.5,
 'savefig.facecolor':'white','axes.facecolor':'white','text.color':'#18282f','axes.labelcolor':'#18282f'})
lib=str(ROOT/'.runtime')
def extended_inputs():
    # Never export individual records. The resampling bridge is private and temporary.
    master=pd.read_parquet(ROOT/'data_derived/charls_gi_inflamm_master.parquet')
    d=master[master.flag_main_analysis].copy()
    assert len(d)==ST['after_excluding_known_cancer']
    density=[];summary=[]
    for y in [2011,2015]:
        sub=d if y==2011 else d[d.flag_paired_blood.eq(1)]
        for g in range(3):
            rows=sub[sub[f'gi_pheno_main_{y}']==g]
            for marker in ['crp','hb']:
                x=rows[f'{marker}_{y}'].dropna().to_numpy(dtype=float)
                if marker=='crp':
                    assert min(x)>0
                    z=np.log(x)
                else:z=x
                grid=np.linspace(*np.quantile(z,[.01,.99]),120)
                h=gaussian_kde(z)(grid)
                density.extend(zip([y]*len(grid),[g]*len(grid),[marker]*len(grid),np.exp(grid) if marker=='crp' else grid,h/h.max()))
                summary.append([y,g,marker,len(x),*np.quantile(x,[.25,.5,.75])])
    pd.DataFrame(density,columns=['year','group','marker','value','width']).to_csv(T/'05_phenotype_density.csv',index=False)
    pd.DataFrame(summary,columns=['year','group','marker','n','p25','median','p75']).to_csv(T/'05_phenotype_quantiles.csv',index=False)
    q=[]
    for case,mask in [('UC',d.w6_uc.eq(1)),('Control',d.w6_any_ibd.eq(0))]:
        s=d[mask];x=s.crp_2015.dropna();a=s.anemia_2015.dropna()
        q.append(['Unscreened',case,len(s),len(x),*x.quantile([.25,.5,.75]),len(a),int(a.sum())])
    b=read('04_W6_pure_blood');s=one(b,scope='all',model='crp',outcome='uc',year=2015);a=one(b,scope='all',model='anemia',outcome='uc',year=2015)
    pure=one(read('04_W6_purification'),scope='all',outcome='uc')
    for case,field,n in [('UC','case',pure.all_positive_visits_clean),('Control','control',pure.control_clean)]:
        med,lo,hi=map(float,s[field+'_value'].split('/'));hits,total=map(int,re.match(r'(\d+)/(\d+)',a[field+'_value']).groups())
        q.append(['Screened',case,n,s['n_case' if case=='UC' else 'n_ctrl'],lo,med,hi,total,hits])
    pd.DataFrame(q,columns=['screen','group','people','n_crp','q1','median','q3','n_anemia','anemia']).to_csv(T/'05_uc_blood_comparison.csv',index=False)
    with tempfile.TemporaryDirectory(dir=lib) as tmp:
        z=Path(tmp);keys=['log_crp_2011','hb_2011','mcv_2011','plt_2011','age_2011','sex_2011','rural_2011','education_harmonized_2011','smoking_status_2011','w6_uc','w6_cd','w6_any_ibd','w6_ibd_with_gi_diag']
        d[keys].astype("Float64").to_csv(z/'cv.csv',index=False)
        code=r'''
a<-commandArgs(TRUE);.libPaths(c(file.path(a[3],"Rlib-4.6"),.libPaths()));source(file.path(a[2],"03_wave6.R"));source(file.path(a[2],"04_w6.R"))
d<-read.csv(file.path(a[1],"cv.csv"))
r<-list()
for(k in c("uc","cd","any_ibd","ibd_with_gi_diag")){
 v<-na.omit(data.frame(Y=d[[paste0("w6_",k)]],log_crp=d$log_crp_2011,Hb_1g=d$hb_2011,MCV_10fL=d$mcv_2011/10,PLT_50=d$plt_2011/50,age10=(d$age_2011-60)/10,female=d$sex_2011-1,rural=d$rural_2011,education=factor(d$education_harmonized_2011),smoke=factor(d$smoking_status_2011)))
 set.seed(3103+2011);fold<-integer(nrow(v));for(j in 0:1){ii<-which(v$Y==j);fold[ii]<-sample(rep(1:5,length.out=length(ii)))}
 r[[k]]<-data.frame(outcome=k,n=nrow(v),cases=sum(v$Y),t(auc04(v,fold)))
}
write.csv(do.call(rbind,r),file.path(a[1],"auc.csv"),row.names=FALSE)
'''
        (z/'cv.R').write_text(code);subprocess.run(['Rscript',str(z/'cv.R'),tmp,str(ROOT/'scripts'),lib],check=True)
        out=pd.read_csv(z/'auc.csv');prev=read('03_w6_prediction')
        for r in out.itertuples():
            p=one(prev,model=f'W6/2011/w6_{r.outcome}/joint_blood')
            assert np.isclose(r.auc,p.AUC_oof,rtol=0,atol=1e-10) and r.n==p.n and r.cases==p.cases
        out.outcome=out.outcome.replace({'ibd_with_gi_diag':'ibd_diag'})
        out.to_csv(T/'05_baseline_oof_auc.csv',index=False)

class Canvas:
    def __init__(self,h,w=8.0):
        self.w=w;self.h=h;self.fig=plt.figure(figsize=(w,h))
    def ax(self,x,y,w,h):return self.fig.add_axes([x/self.w,1-(y+h)/self.h,w/self.w,h/self.h])
    def txt(self,x,y,s,**kw):
        symbols={'●':'o','◆':'D','■':'s'}
        if s[:1] in symbols:
            mark=Line2D([x/self.w],[1-y/self.h],marker=symbols[s[0]],ms=4,lw=0,color=kw.get('color',NAVY),transform=self.fig.transFigure)
            self.fig.add_artist(mark);s=s[1:].lstrip();x+=.08
        self.fig.text(x/self.w,1-y/self.h,s,ha=kw.pop('ha','left'),va='center',**kw)
    def head(self,x,y,letter,title):
        self.txt(x,y,letter,fontsize=12,weight='bold',color=NAVY)
        self.txt(x+.25,y,title,fontsize=9.5,weight='bold')
    def save(self,name):
        self.fig.canvas.draw()
        renderer=self.fig.canvas.get_renderer()
        rendered=list(self.fig.texts)
        for a in self.fig.axes:
            rendered.extend(a.texts)
            if not a.axison:continue
            for axis in (a.xaxis,a.yaxis):
                rendered.append(axis.label)
                for tick in axis._update_ticks():rendered.extend([tick.label1,tick.label2])
        for s in rendered:
            if not s.get_visible() or not s.get_text():continue
            b=s.get_window_extent(renderer);cap=self.fig.bbox
            if b.width and (b.x0<-.5 or b.y0<-.5 or b.x1>cap.width+.5 or b.y1>cap.height+.5):raise ValueError(('outside figure',name,s.get_text(),b))
        for fmt in ['svg','pdf','png']:self.fig.savefig(OUT/f'{name}.{fmt}',dpi=300)
        svg=ET.parse(OUT/f'{name}.svg');assert len(svg.findall('.//{*}text'))>5
        with fitz.open(OUT/f'{name}.pdf') as doc:
            assert len(doc)==1 and len(doc[0].get_text().strip())>30
            assert all(f[2] not in ['Type3','Type 3'] for f in doc[0].get_fonts())
            page=doc[0];words=page.get_text('words')
            for i,word in enumerate(words):
                box=fitz.Rect(word[:4]);assert page.rect.contains(box),(name,word)
                for other in words[:i]:
                    if word[5:7]==other[5:7]:continue
                    obox=fitz.Rect(other[:4])
                    assert (box&obox).get_area()<=.16*min(box.get_area(),obox.get_area()),(name,word[4],other[4])

        with Image.open(OUT/f'{name}.png') as im:assert abs(im.info['dpi'][0]-300)<1;im.verify()
        plt.close(self.fig)
        for fmt in ['svg','pdf','png']:
            f=OUT/f'{name}.{fmt}';print(f.relative_to(ROOT),f.stat().st_size)
def grid(a,axis='x'):a.grid(axis=axis,ls=':',lw=.55,color='#cad2d5');a.set_axisbelow(True)
def err(a,y,r,c,marker='o'):
    a.errorbar(r.estimate,y,xerr=[[r.estimate-r.lower],[r.upper-r.estimate]],fmt=marker,ms=4,color=c,elinewidth=1,capthick=.8,capsize=2)
def prep(a,labels,ref=1,xlab='Hazard ratio (95% CI)'):
    a.set_yticks(range(len(labels)),labels);a.set_ylim(len(labels)-.4,-.65)
    a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0,pad=4)
    a.axvline(ref,color=GRAY,ls='--',lw=.8);a.set_xlabel(xlab);grid(a)
def legend(c,x,y,labels,colors,markers=None,step=1.5):
    for i,(label,color) in enumerate(zip(labels,colors)):
        c.txt(x+i*step,y,('●' if markers is None else markers[i])+'  '+label,color=color,fontsize=8)
def endpoint_panel(c,x,y,w,h,g,groups):
    a=c.ax(x,y,w,h);prep(a,list(OUTCOMES.values()))
    for j,(i,color,mk) in enumerate(groups):
        for n,k in enumerate(OUTCOMES):err(a,n+(j-(len(groups)-1)/2)*.22,mi(g,i,k),color,mk)
    return a
def decimal_log_axis(ax, ticks, labels, gid):
    ax.set_yscale('log')
    ax.set_yticks(ticks, labels=labels)
    ax.yaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    ax.yaxis.set_gid(gid)
    ax.yaxis.get_offset_text().set_visible(False)

def fig1():
    c=Canvas(10.57);c.head(.15,.19,'A','Selection of the baseline and repeat-blood cohorts')
    f=read('04_flow').set_index('year');b=f.loc[2011];l=f.loc[2015]
    a=c.ax(.15,.42,7.65,2.6);a.set_xlim(0,1);a.set_ylim(0,1);a.axis('off')
    def node(x,y,s,w=.27):
        a.add_patch(FancyBboxPatch((x-w/2,y-.072),w,.144,boxstyle='round,pad=.004,rounding_size=.015',lw=.65,edgecolor='#a3b1b8',facecolor='#f5f8f9'))
        a.text(x,y,s,ha='center',va='center',fontsize=8)
    def line(x,y,X,Y):a.annotate('',(X,Y),(x,y),arrowprops=dict(arrowstyle='->',lw=.75,color=GRAY,shrinkA=0,shrinkB=0))
    n=lambda key:f"{ST[key]:,}"
    node(.15,.89,'2011 demographics + blood\n'+n('start_demography_blood'));node(.15,.55,'Age-eligible baseline\n'+n('baseline'))
    line(.15,.815,.15,.628);a.text(.17,.72,f"Missing age/interview −{n('excluded_age_or_interview')}\nAge <45 years −{n('excluded_age_lt45')}",va='center',fontsize=8)
    node(.15,.18,'Wave 6 observed\n'+n('wave6_observed'));line(.15,.474,.15,.258)
    node(.51,.55,'Exclude known cancer\n'+n('after_excluding_known_cancer'))
    line(.29,.55,.369,.55);a.text(.329,.62,'−'+n('cancer_positive'),ha='center')
    node(.83,.55,'Paired blood, cancer excluded\n'+n('paired_after_excluding_known_cancer'),.30);line(.65,.55,.675,.55)
    for x,row,title in [(.51,b,'Phenotype'),(.83,l,'Trajectory')]:
        node(x,.18,f'{title} classified  {row.typed:,}\nMortality MICE  {row.mi_time_valid:,}',.29);line(x,.474,x,.258)
    c.head(.15,3.19,'B','Blood markers by digestive phenotype');density=read('05_phenotype_density');s=read('05_phenotype_quantiles')
    legend(c,.82,3.48,['No GI','Non-Inflamm GI','Inflamm-GI'],COL,step=2.17)
    for i,key in enumerate(['crp','hb']):
        a=c.ax(.72+3.95*i,3.76,3.0,1.45)
        for j,y in enumerate([2011,2015]):
            for g in range(3):
                k=select(density,year=y,group=g,marker=key);v=one(s,year=y,group=g,marker=key);pos=j*4+g
                a.fill_betweenx(k.value,pos-.38*k.width,pos+.38*k.width,color=COL[g],alpha=.42,lw=.6)
                a.plot([pos,pos],[v.p25,v.p75],color=COL[g],lw=3);a.plot(pos,v['median'],'o',ms=3,color='white',mec=COL[g],mew=.6)
        a.set_xticks([1,5],['2011','2015']);grid(a,'y');a.set_ylabel('hs-CRP (mg/L)' if i==0 else 'Hemoglobin (g/dL)')
        if i==0:
            upper=density.loc[density.marker.eq('crp'),'value'].max()
            ticks=[0.1,1,10]+[t for t in (30,100) if t<=upper]
            decimal_log_axis(a,ticks,[f'{t:g}' for t in ticks],'hscrp-decimal-axis')
        else:
            for cut,sex,sty in [(12,'F',':'),(13,'M','--')]:
                a.axhline(cut,color=GRAY,lw=.8,ls=sty)
            a.set_xlim(-.65,7.05)
    c.txt(.34,5.64,'Density spans P1–P99; bars show IQR, dots the median. WHO thresholds: women 12 (dotted), men 13 g/dL (dashed).')
    c.head(.15,6.02,'C','Baseline phenotype and incident outcomes');c.head(4.21,6.02,'D','Factorial and component contrasts')
    legend(c,.24,6.34,['Non-Inflamm GI','Inflamm-GI'],[BLUE,RED],['●','◆'],1.8)
    endpoint_panel(c,1.38,6.65,2.35,2.75,BASE,[(1,BLUE,'o'),(2,RED,'D')])
    a=c.ax(5.57,6.65,2.12,2.75);labels=['G0 (reference)','G1: axis only','G2: GI only','G3: both','GI + CRP only','GI + anemia only','GI + both markers','Persistent trajectory'];prep(a,labels)
    for j,(o,color,mk) in enumerate([('death',NAVY,'o'),('frailty',GOLD,'s')]):
        a.plot(1,(j-.5)*.24,mk,color=color,ms=4)
        rows=[mi(FOUR,i,o) for i in [1,2,3]]+[one(read('04_MI_components'),model='components',outcome=o,term='grp'+str(i)) for i in [2,3,4]]+[mi(LM,3,o)]
        for n,r in enumerate(rows,1):err(a,n+(j-.5)*.24,r,color,mk)
    legend(c,4.40,6.34,['Mortality','Frailty'],[NAVY,GOLD],['●','■'],1.55);a.axhline(3.5,color=GRAY,lw=.55);a.axhline(6.5,color=GRAY,lw=.55)
    c.txt(.22,9.98,'C: Inflamm-GI HRs — '+', '.join(f'{OUTCOMES[o]} {mi(BASE,2,o).estimate:.2f}' for o in ['death','frailty','iadl','adl'])+'.')
    c.txt(.22,10.17,'D: G1–G3 versus G0 (MICE); components versus no GI (MICE); persistent versus never (2015 landmark, MICE).')
    ana=one(read('04_MI_components'),model='components',outcome='frailty',term='grp3')
    c.txt(.22,10.41,f'D: axis only and mortality, HR {mi(FOUR,1,"death").estimate:.2f}; GI + anemia only and frailty, HR {ana.estimate:.2f}.')
    c.save('Figure_1_Cohort_Phenotype_Dissociation')


def fig2():
    c=Canvas(10.45);c.head(.15,.20,'A','Repeat-blood trajectories from the 2015 landmark')
    names=['Remitted','New onset','Persistent'];colors=[BLUE,GOLD,RED];marks=['o','s','D']
    legend(c,.72,.52,names,colors,['●','■','◆'],1.98)
    endpoint_panel(c,1.4,.78,3.25,1.8,LM,list(zip([1,2,3],colors,marks)))
    c.txt(5.05,1.02,'Persistent Inflamm-GI',weight='bold')
    for j,k in enumerate(OUTCOMES):
        c.txt(5.05,1.27+j*.235,OUTCOMES[k]);c.txt(7.82,1.27+j*.235,ratio(mi(LM,3,k)),ha='right')
    c.txt(.24,3.10,'Reference: no Inflamm-GI at either visit. Risk sets exclude prevalent outcome at landmark.')
    c.head(.15,3.40,'B','Frailty incidence and sex-specific hemoglobin from the 2015 landmark')
    curves=read('04_MI_landmark_CIF'); hb=read('04_MI_centered_Hb_RCS')
    ax=c.ax(.68,3.96,2.95,1.32); grid(ax,'y')
    colors=[GRAY,BLUE,GOLD,RED]; labs=['Never','Remitted','New onset','Persistent']
    for j,(col,label) in enumerate(zip(colors,labs)):
        z=select(curves,group=j).sort_values('time');ax.step(z.time,z.CIF*100,where='post',color=col,lw=1.3)
        c.txt(.28+(j%2)*1.75,5.87+(j//2)*.21,f'{label}  {z.CIF.iloc[-1]*100:.1f}%',color=col)
    ax.set(xlim=(0,8),xlabel='Years since landmark',ylabel='Frailty CIF (%)');ax.set_xticks([0,2,4,6,8])
    ax.yaxis.set_gid('cif-decimal-axis');ax.yaxis.set_major_formatter(mpl.ticker.StrMethodFormatter('{x:g}'))
    c.txt(.66,3.69,'Adjusted curves; 8-year risks below',weight='bold')
    c.txt(.28,6.30,'Unadjusted Gray test: P '+fmtp(curves.gray_p.iloc[0]))
    ax=c.ax(4.60,3.96,2.98,1.32);grid(ax,'y');ax.axhline(1,ls=':',color=GRAY,lw=.8)
    for k,col,ls in [('death',NAVY,'-'),('frailty',RED,'--')]:
        z=select(hb,outcome=k).sort_values('value');ax.plot(z.value,z.estimate,color=col,ls=ls,lw=1.4);ax.fill_between(z.value,z.lower,z.upper,color=col,alpha=.13,lw=0)
    ax.axvline(0,color=GRAY,ls=':',lw=.7);ax.set(xlabel='2015 Hb minus WHO cutoff (g/dL)',ylabel='HR (95% CI)')
    ticks=[v for v in [.4,.6,.8,1.,1.5,2.,3.,4.] if hb.lower.min()*.95<v<hb.upper.max()*1.05]
    decimal_log_axis(ax,ticks,[f'{v:.1f}' for v in ticks],'rcs-decimal-axis-1')
    legend(c,4.54,3.68,['Mortality','Frailty'],[NAVY,RED],step=1.65)
    for j,(k,col) in enumerate([('death',NAVY),('frailty',RED)]):
        v=one(read('04_MI_centered_Hb_tests'),outcome=k)
        c.txt(4.19,5.87+j*.21,f'{OUTCOMES[k]}: overall P {fmtp(v.p_overall)}, nonlinear P {fmtp(v.p_nonlinear)}',color=col)
    c.txt(4.19,6.30,'Reference: 13 g/dL (men), 12 g/dL (women).')
    c.head(.15,6.54,'C','Balance after IPTW');c.head(4.01,6.54,'D','Frailty across sensitivity analyses')
    bal=read('03_iptw_balance');g=bal.groupby('variable')[['before','after']].agg(lambda z:z.abs().max()).sort_values('before')
    labels={'age10':'Age','female':'Female','rural':'Rural residence','nonag_hukou':'Non-agricultural hukou','education2':'Upper secondary','education3':'Tertiary education','married':'Partnered','log_cons':'Consumption','smoke1':'Former smoker','smoke2':'Current smoker','drink':'Alcohol','bmi5':'BMI','lung':'Lung disease','memory':'Memory disorder','liver':'Liver disease','heart':'Heart disease','kidney':'Kidney disease'}
    a=c.ax(1.63,7.02,1.93,2.99);a.set_yticks(range(len(g)),[labels.get(i,i.capitalize()) for i in g.index]);a.tick_params(axis='y',length=0)
    for i,r in enumerate(g.itertuples()):a.plot([r.before,r.after],[i,i],color='#cbd0d2',lw=.7)
    a.scatter(g.before,range(len(g)),s=11,color=GRAY);a.scatter(g.after,range(len(g)),s=11,color=BLUE,marker='D');a.axvline(.1,color=NAVY,lw=.8,ls='--');a.set_xlabel('Maximum pairwise |SMD|');a.margins(y=.025);grid(a)
    legend(c,.30,6.78,[f'Before {g.before.max():.3f}',f'After {g.after.max():.3f}'],[GRAY,BLUE],['●','◆'],1.47)
    r=[mi(BASE,2,'frailty'),one(SC,model='main_CCA',term='grp2',outcome='frailty'),mi(BASE,2,'frailty','FG_upper'),one(read('03_iptw_effects'),model='IPTW/frailty/Weibull',term='grp2')]
    lab=['MICE primary','Complete case','Fine–Gray (sHR)','IPTW']
    for nm,desc in [('strict','Clinical CRP cutoff'),('treated_GI_only','Treated GI'),('no_high_CRP','Exclude CRP >10'),('cancer_confirmed_negative','Confirmed cancer-free'),('W2_lag','Wave 2 lag'),('blood_weight_PSU','Blood weight + PSU')]:
        r.append(one(SC,model=nm,term='grp2',outcome='frailty'));lab.append(desc)
    items=read('04_FI_items');fi=read('04_MI_FI_incidence')
    for nm in ['no_function','neither']:
        r.append(one(fi,model=nm,term='grp2'));lab.append(f'FI, {one(items,variant=nm,year=2011)["items"]} items')
    n=mi(BASE,2,'nco');r.append(n);lab.append('Hip fracture (control)')
    a=c.ax(5.73,7.08,2.02,2.91);prep(a,lab);a.axhline(len(lab)-1.5,ls='--',lw=.7,color=GRAY)
    for i,v in enumerate(r):err(a,i,v,RED if i==0 else GRAY if i==len(r)-1 else NAVY)
    ev=one(read('04_E_values'),model=BASE,analysis='MICE',outcome='frailty',term='grp2')
    c.txt(4.1,6.82,f'E-value {ev.E_point_common:.2f} (CI limit {ev.E_limit_common:.2f}); hip fracture P {fmtp(n.p)}')
    c.save('Figure_2_Trajectories_RCS_Robustness')

def fig3():
    c=Canvas(8.8);c.head(.15,.20,'A','Symptoms and antibiotic use at the Wave 6 interview')
    sym=read('03_w6_symptoms');sx=read('04_W6_symptom_OR');p=one(read('04_W6_prevalence'),scope='all',outcome='any_ibd',year=2011)
    keys=['gastritis','diarrhea','indigestion','antibiotic'];labels=['Gastritis','Diarrhea','Indigestion','Antibiotic use']
    c.txt(.28,.51,f'Any IBD: {p.cases:,} people     No IBD: {p.n-p.cases:,} people')
    legend(c,4.13,.51,['All interviews','Excluding proxy interviews'],[NAVY,BLUE],['●','◆'],1.40)
    a=c.ax(1.35,.80,2.32,1.25);b=c.ax(4.32,.80,2.02,1.25)
    c.txt(6.82,.76,'All',ha='center',weight='bold');c.txt(7.56,.76,'Non-proxy',ha='center',weight='bold')
    for i,k in enumerate(keys):
        s=[one(sym,group='any_ibd',state=j,symptom=k) for j in [0,1]]
        rates=[100*x.visit_hits/x.visit_valid for x in s]
        a.plot(rates,[i,i],color='#aab8bc');a.plot(rates[0],i,'o',color=GRAY,ms=5);a.plot(rates[1],i,'D',color=RED,ms=5)
        for j,(scope,col,mk) in enumerate([('all',NAVY,'o'),('nonproxy_visits',BLUE,'D')]):
            r=one(sx,model=scope,outcome='any_ibd',term=k);err(b,i+(j-.5)*.24,r,col,mk)
            c.txt(6.82+.74*j,.80+(i+.65)/4.25*1.25,f'{r.estimate:.2f}',ha='center',color=col)
    a.set_yticks(range(4),labels);a.set_ylim(3.5,-.5);grid(a);a.set_xlabel('Positive visits among valid responses (%)');prep(b,['']*4,xlab='Adjusted odds ratio (95% CI)')
    c.txt(.65,2.62,'● No IBD',color=GRAY);c.txt(1.68,2.62,'◆ Any IBD',color=RED)
    c.head(.15,3.04,'B','Discrimination of structured self-reports by joint blood-marker models')
    au=read('04_W6_OOF_AUC');base=read('05_baseline_oof_auc')
    a=c.ax(1.52,3.72,4.18,1.36);keys=['uc','cd','any_ibd','ibd_diag']
    prep(a,['UC','CD','Any IBD','IBD + GI diagnosis'],ref=.5,xlab='Five-fold out-of-fold AUC (95% DeLong CI)')
    legend(c,.61,3.39,['2011 blood','2015 blood','Cumulative blood'],[NAVY,BLUE,RED],['●','■','◆'],2.25)
    for i,k in enumerate(keys):
        rows=[one(base,outcome=k)]+[one(au,outcome=k,scope='all',origin=o,model='joint_CBC') for o in ['proximal_2015','cumulative_mean']]
        for j,(r,col,mk) in enumerate(zip(rows,[NAVY,BLUE,RED],['o','s','D'])):
            a.errorbar(r.auc,i+(j-1)*.21,xerr=[[r.auc-r.lo],[r.hi-r.auc]],fmt=mk,ms=4,color=col,capsize=2)
    c.txt(.25,5.61,'Age, sex, rurality, education and smoking included. Estimates use the available sample for each marker window.')
    cd=one(read('04_W6_OR'),model='joint_CBC',term='logCRP',scope='all',origin='cumulative_mean',outcome='cd')
    c.txt(5.93,4.07,'CD: inverse log-CRP association',color=RED,weight='bold')
    c.txt(5.93,4.28,f'aOR {cd.estimate:.2f} ({cd.lower:.2f}–{cd.upper:.2f})',color=RED)
    c.txt(5.93,4.49,f'Cumulative joint model, P {fmtp(cd.p)}',color=RED)
    c.head(.15,6.00,'C','Hemoglobin and inflammation after the symptom and antibiotic screen')
    q=read('05_uc_blood_comparison');a=c.ax(1.3,6.60,2.23,1.14);b=c.ax(5.02,6.60,2.29,1.14)
    for i,stage in enumerate(['Unscreened','Screened']):
        for j,(gr,col,mk) in enumerate([('Control',GRAY,'o'),('UC',RED,'D')]):
            r=one(q,screen=stage,group=gr);y=i+(j-.5)*.25
            a.errorbar(r['median'],y,xerr=[[r['median']-r.q1],[r.q3-r['median']]],fmt=mk,color=col,ms=4,capsize=2)
            pct=100*r.anemia/r.n_anemia;b.plot(pct,y,mk,color=col,ms=5);b.annotate(f'{pct:.1f}%',(pct,y),xytext=(6,0),textcoords='offset points',va='center')
    ylab=[f"{s} UC\n(n = {one(q,screen=s,group='UC').people:,})" for s in ['Unscreened','Screened']]
    for ax in [a,b]:ax.set_ylim(1.4,-.4);ax.set_yticks([0,1],ylab);grid(ax)
    b.set_xlim(0,max(100*q.anemia/q.n_anemia)*1.45);a.set_xlabel('2015 hs-CRP, median (IQR), mg/L');b.set_xlabel('2015 WHO anemia prevalence (%)')
    legend(c,.75,6.31,['No IBD control','Self-reported UC'],[GRAY,RED],['●','◆'],2.18)
    pure=read('04_W6_pure_blood');v=one(pure,model='anemia',scope='all',outcome='uc',year=2015);z=one(pure,model='crp',scope='all',outcome='uc',year=2015)
    c.txt(.22,8.25,f'Screened UC: anemia {v.case_value}, aOR {ratio(v)}, P {v.p:.4f}; per log-CRP aOR {ratio(z)}, P {z.p:.3f}.')
    c.txt(.22,8.52,'Exploratory small subgroup. Screening required absence of gastritis and recent antibiotics at every qualifying visit.')
    c.save('Figure_3_Wave6_IBD_Validity_Purification')

def fig4():
    c=Canvas(5.25);c.head(.15,.22,'A','Outcome associations under two baseline definitions')
    rev=read('04_revision_MICE');sh=read('04_revision_shift');cnt=read('04_revision_counts')
    legend(c,1.13,.54,['Prospective GI','Harmonized GI'],[NAVY,RED],['●','◆'],2.12);c.txt(7.0,.55,'HR shift',weight='bold')
    a=c.ax(1.45,.86,4.96,1.27);prep(a,list(OUTCOMES.values()))
    for i,k in enumerate(OUTCOMES):
        params=dict(outcome=k,method=primary(k),term='grp2')
        r,h=[one(rev,model='revision_'+m,**params) for m in ['raw','harm']]
        a.plot([r.estimate,h.estimate],[i-.12,i+.12],color='#bbc3c7',lw=.8);err(a,i-.12,r,NAVY);err(a,i+.12,h,RED,'D')
        total=one(sh,model='total',**params);a.text(1.15,i,f'{total.percent_change:+.1f}%',transform=a.get_yaxis_transform(),va='center')
    c.head(.15,2.86,'B','Contribution of each direction of retrospective revision')
    n1=one(cnt,raw=0,harmonized=1).n;n2=one(cnt,raw=1,harmonized=0).n
    legend(c,.38,3.16,[f'No to yes (flag 5; n = {n1:,})',f'Yes to no (flag 6; n = {n2:,})'],[BLUE,GOLD],['●','■'],3.73)
    a=c.ax(1.45,3.45,5.67,1.17);prep(a,list(OUTCOMES.values()),ref=0,xlab='Contribution to relative HR change (%) with 95% CI')
    for i,k in enumerate(OUTCOMES):
        for j,(spec,col,mk) in enumerate([('up_shapley',BLUE,'o'),('down_shapley',GOLD,'s')]):
            r=one(sh,model=spec,outcome=k,method=primary(k),term='grp2')
            a.errorbar(r.percent_change,i+(j-.5)*.25,xerr=[[r.percent_change-r.percent_lower],[r.percent_upper-r.percent_change]],fmt=mk,color=col,ms=4,capsize=2)
    c.txt(.22,5.14,'Order-averaged contributions add on the log-HR scale; percentages combine multiplicatively.')
    c.save('Figure_4_Harmonized_LookAhead_Bias_Audit')
STRATA={'age60':('Age','<60 years','≥60 years'),'female':('Sex','Men','Women'),'rural':('Residence','Urban','Rural'),'ever_smoker':('Smoking','Never','Ever'),'bmi24':('BMI','<24 kg/m²','≥24 kg/m²'),'arthritis':('Arthritis','Absent','Present')}
def figS():
    c=Canvas(7.28);d=read('04_MI_subgroups')
    for j,k in enumerate(['frailty','iadl']):
        c.head(.15,.18+j*3.54,'AB'[j],f'{OUTCOMES[k]} by prespecified subgroup')
        y=.72+j*3.54;h=2.22
        a=c.ax(3.25,y,2.10,h);prep(a,['']*12);a.set_xlim(.48,max(select(d,outcome=k,term='grp2').upper)*1.03)
        for xx,label in [(.2,'Subgroup'),(1.65,'N / events'),(5.53,'HR (95% CI)'),(7.0,'P / BH q')]:c.txt(xx,y-.19,label,weight='bold')
        for m,(s,labels) in enumerate(STRATA.items()):
            for l in [0,1]:
                r=one(d,model=s,term='grp2',outcome=k,level=l);n=2*m+l;err(a,n,r,RED if l else NAVY,'D' if l else 'o')
                ty=y+(n+.65)/(12+.25)*h
                c.txt(.2,ty,labels[l+1] if l else labels[0]+' · '+labels[l+1]);c.txt(1.65,ty,f'{r.n:,.0f} / {r.events:,.0f}');c.txt(5.53,ty,ratio(r))
                if not l:c.txt(7.0,ty,f'{fmtp(r.interaction_p)} / {fmtp(r.interaction_BH_q)}')
    c.txt(.21,7.12,'Inflamm-GI versus no GI; MICE Model 3. Counts are rounded means across imputations; BH covers 24 interaction tests.')
    c.save('Figure_S1_Subgroup_Forest')
if __name__=='__main__':
    assert (ROOT/'data_derived').is_dir() and (ROOT/'.runtime').is_dir()
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--layout-only',action='store_true',help='Reuse the locked aggregate inputs without refitting or writing statistics.')
    args=parser.parse_args()
    OUT.mkdir(exist_ok=True)
    with warnings.catch_warnings():
        warnings.filterwarnings('error',message='.*[Gg]lyph.*missing.*')
        if not args.layout_only:extended_inputs()
        for f in [fig1,fig2,fig3,fig4,figS]:f()

