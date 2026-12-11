"""Export manuscript tables, keyed numerical sources and a STROBE cohort reporting map."""
from pathlib import Path
import importlib,hashlib,json,zipfile,sys,os,re,argparse,subprocess,tempfile
from datetime import datetime
import pandas as pd
import numpy as np
from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from openpyxl import load_workbook
fig=importlib.import_module('05a_generate_publication_figures')
ROOT,T,ST,BASE,FOUR,LM=fig.ROOT,fig.T,fig.ST,fig.BASE,fig.FOUR,fig.LM
read,one,select,mi,primary=fig.read,fig.one,fig.select,fig.mi,fig.primary
O=dict(fig.OUTCOMES,nco='Hip fracture');R=ROOT/'results'
GN={BASE:['No GI','Non-Inflamm GI','Inflamm-GI'],FOUR:['G0','G1','G2','G3'],LM:['Never','Remitted','New onset','Persistent']}
SCOPE={'all':'All','nonproxy_visits':'Non-proxy visits','never_proxy_person':'Never flagged as proxy'}
W6={'uc':'UC','cd':'CD','any_ibd':'Any IBD','ibd_diag':'IBD + GI diagnosis'}
V={'age':'Age, years','bmi_screened':'BMI, kg/m²','waist_cm_screened':'Waist, cm','sleep_hours':'Sleep, h/night','hb':'Hemoglobin, g/dL','hct':'Hematocrit, %','mcv':'MCV, fL','plt':'Platelets, 10⁹/L','wbc':'Leukocytes, 10⁹/L','hdl':'HDL-C, mg/dL','ldl':'LDL-C, mg/dL','tc':'Total cholesterol, mg/dL','hba1c':'HbA1c, %','consumption_pc':'Consumption per capita, yuan','log_consumption_pc':'Log consumption per capita','crp':'hs-CRP, mg/L','tg':'Triglycerides, mg/dL','glu':'Glucose, mg/dL','crea':'Creatinine, mg/dL','bun':'BUN, mg/dL','ua':'Uric acid, mg/dL','cysc':'Cystatin C, mg/L','phr':'Platelet/hemoglobin ratio','tyg':'Triglyceride–glucose index','sex':'Sex','rural':'Residence','hukou':'Hukou','education_harmonized':'Education','marital':'Marital status','smoking_status':'Smoking','drank_last_year':'Alcohol in last year','pa_vigorous':'Vigorous activity','pa_moderate':'Moderate activity','pa_light':'Light activity','lung':'Chronic lung disease','liver':'Liver disease','kidney':'Kidney disease','heart':'Heart disease','memory':'Memory disorder','arthritis':'Arthritis or rheumatism','anemia':'WHO anemia','high_crp':'High hs-CRP','fasting_yes':'Fasting blood draw','age10':'Age (per decade)','female':'Sex','nonag_hukou':'Hukou','log_cons':'Log consumption','smoke':'Smoking','drink':'Alcohol','bmi5':'BMI (per 5 kg/m²)','high_crp_only':'High hs-CRP only'}
levels={'sex':{1:'Male',2:'Female'},'rural':{0:'Urban',1:'Rural'},'hukou':{1:'Agricultural',2:'Non-agricultural',3:'Unified',4:'No hukou'},'education_harmonized':{1:'Below lower secondary',2:'Upper secondary/vocational',3:'Tertiary'},'marital':{1:'Married',3:'Partnered',4:'Separated',5:'Divorced',7:'Widowed',8:'Never married'},'smoking_status':{0:'Never',1:'Former',2:'Current'}}
def human(k):return V.get(k,str(k).replace('_',' ').capitalize())
def pval(v):return '—' if pd.isna(v) else ('<0.001' if v<.001 else f'{v:.3f}')
def ci(r,s='',digits=2,incp=False):
    separator=' to ' if min(r['lower'+s],r['upper'+s])<0 else '–'
    val=f'{r["estimate"+s]:.{digits}f} ({r["lower"+s]:.{digits}f}{separator}{r["upper"+s]:.{digits}f})'
    return val+(f', {pval(r["p"+s])}' if incp else '')
def ne(r):return f'{int(r.n):,} / {int(r.events):,}'
def auc(r):return f'{r.auc:.3f} ({r.lo:.3f}–{r.hi:.3f})'
def oxml(tag,**kw):
    e=OxmlElement('w:'+tag)
    for k,v in kw.items():e.set(qn('w:'+k),str(v))
    return e
def setfont(r,size,bold=False):
    r.font.name='Times New Roman';r.font.size=Pt(size);r.bold=bold;r.font.color.rgb=RGBColor(0,0,0)
    r._element.get_or_add_rPr().rFonts.set(qn('w:eastAsia'),'Times New Roman')
class Book:
    def __init__(self):
        self.doc=Document();self.count=0
        sec=self.doc.sections[0];sec.page_width=Inches(8.5);sec.page_height=Inches(11);sec.left_margin=sec.right_margin=Inches(.55);sec.top_margin=Inches(.64);sec.bottom_margin=Inches(.66)
        norm=self.doc.styles['Normal'];norm.font.name='Times New Roman';norm.font.size=Pt(9.5);pf=norm.paragraph_format;pf.space_after=Pt(2);pf.line_spacing=1.03
        footer=sec.footer.paragraphs[0];footer.alignment=WD_ALIGN_PARAGRAPH.CENTER;footer._p.append(oxml('fldSimple',instr='PAGE'))
    def block(self,title,heads,rows,note,widths=None,chunk=27):
        rows=list(rows)
        assert rows,title
        for off in range(0,len(rows),chunk):
            if self.count:self.doc.add_page_break()
            self.count+=1;p=self.doc.add_paragraph();p.paragraph_format.space_after=Pt(7);p.paragraph_format.keep_with_next=True;setfont(p.add_run(title+(' — continued' if off and '(continued)' not in title else '')),12,True)
            table=self.doc.add_table(rows=0,cols=len(heads));table.autofit=False
            ws=widths or [1]*len(heads);ws=[7.4*x/sum(ws) for x in ws]
            for col,w in zip(table.columns,ws):col.width=Inches(w)
            edges=oxml('tblBorders')
            for side in ['top','left','bottom','right','insideH','insideV']:
                edges.append(oxml(side,val='single' if side in ('top','bottom') else 'nil',sz=12,color='000000'))
            table._tbl.tblPr.append(edges)
            for i,row in enumerate([heads]+rows[off:off+chunk]):
                cells=table.add_row().cells;pr=cells[0]._tc.getparent().get_or_add_trPr();pr.append(oxml('cantSplit'))
                if i==0:pr.append(oxml('tblHeader',val='true'))
                for j,(cell,value) in enumerate(zip(cells,row,strict=True)):
                    cell.width=Inches(ws[j]);p=cell.paragraphs[0];p.paragraph_format.space_after=Pt(1.4);p.paragraph_format.space_before=Pt(1.4)
                    if j:p.alignment=WD_ALIGN_PARAGRAPH.RIGHT
                    if i and j in (1,2,3) and title.startswith(('Table 1.', 'Table S1A.')):
                        cell._tc.get_or_add_tcPr().append(oxml('noWrap'))
                    setfont(p.add_run(str(value)),9,i==0)
                    if not i:
                        edge=oxml('tcBorders');edge.append(oxml('bottom',val='single',sz=6,color='000000'));cell._tc.get_or_add_tcPr().append(edge)
            p=self.doc.add_paragraph();p.paragraph_format.space_before=Pt(6);setfont(p.add_run(note),9)
    def save(self,name):
        path=T/name;self.doc.save(path)
        with zipfile.ZipFile(path) as z:assert z.testzip() is None
        assert len(Document(path).tables)==self.count
        print(path.relative_to(ROOT),path.stat().st_size,self.count,'table sections')

NOTE='Model 3 adjusts for age, sex, rurality, hukou, education, marital status, consumption, smoking, alcohol, BMI and baseline chronic conditions; heart disease and stroke are omitted from the CVD risk-set model. HR, hazard ratio; sHR, subdistribution hazard ratio; CI, confidence interval; ADL, activities of daily living; IADL, instrumental ADL; CVD, cardiovascular disease.'
MEASURE='Mortality uses a grouped complementary log–log likelihood. Other HRs use interval-censored Weibull models. Fine–Gray sHRs use event upper bounds and competing death. N/events are method-specific. MICE denotes multiple imputation of covariates with Rubin pooling; CCA denotes complete-case analysis.'
TREAT={'main_CCA':'Primary complete cases','access_common_reference':'Access subset, unadjusted for care','access_adjusted':'Add insurance and care use','access_plus_treatment':'Also adjust for GI treatment','strict':'Clinical CRP cutoff','treated_GI_only':'Treated GI only','no_high_CRP':'Exclude high acute-phase CRP','cancer_confirmed_negative':'Confirmed cancer-free','W2_lag':'Wave 2 delayed entry','weight_common_unweighted':'Weight-eligible, unweighted','blood_weight_PSU':'Blood-weighted, community clusters','trajectory_no_high_CRP':'Trajectory, exclude acute CRP','trajectory_confirmed_negative':'Trajectory, confirmed cancer-free','components':'GI component analysis','gi_pheno_main_2011':'Three-category phenotype','four_2011':'Factorial phenotype'}
COMP=['No GI','GI, neither marker','GI, high CRP only','GI, anemia only','GI, both markers']
def baseline_value(row):
    if row.level!='all':
        return f'{int(row.n_level):,} [{100*row.mean:.1f}%]'
    digits=0 if row.variable in {'consumption_pc','plt'} else 2 if row.variable in {
        'crp','crea','cysc','log_consumption_pc','tyg'} else 1
    def fmt(value):
        return format(value, f',.{digits}f')
    if '[' in row.display:
        return f'{fmt(row.median)} [{fmt(row.p25)}, {fmt(row.p75)}]'
    return f'{fmt(row.mean)} ± {fmt(row.sd)}'

def table1(book,weighted):
    d=select(read('03_table1_'+('weighted' if weighted else 'unweighted')),exposure=BASE);groups=d.groupby('group').n_total.first()
    rows=[]
    for (v,l),z in d.groupby(['variable','level'],sort=False):
        z=z.sort_values('group');var=human(v)
        if l!='all':
            lv=int(l)
            if v in levels:var+=' · '+levels[v][lv]
            elif lv==0:continue
        rows.append([var,*[baseline_value(row) for row in z.itertuples()],pval(z.p.iloc[0]),f'{z.max_abs_SMD.iloc[0]:.3f}'])
    kind='Blood-weighted' if weighted else 'Unweighted'
    number='S1A' if weighted else '1'
    book.block(f'Table {number}. {kind} baseline characteristics by digestive phenotype (N = {sum(groups):,})',
        ['Characteristic',*[f'{g}\n(n = {int(n):,})' for g,n in zip(GN[BASE],groups)],'P','SMD'],rows,
        'Continuous data are mean ± SD or median [IQR]. Categorical data are observed counts [percent among valid responses]; binary variables show yes. ' + ('Percentages and distributions use 2011 blood weights; inference accounts for community clustering. ' if weighted else '') + 'P values compare all three groups. SMD is the maximum absolute pairwise standardized difference. GI, gastrointestinal; hs-CRP, high-sensitivity C-reactive protein; MCV, mean corpuscular volume; BUN, blood urea nitrogen; HDL/LDL, high-/low-density lipoprotein; BMI, body mass index.',[1.94,1.63,1.63,1.63,.78,.59],chunk=24)
def effect_rows(g,ks):
    for o in ks:
        for j in range(1,len(GN[g])):
            a=mi(g,j,o);fg=mi(g,j,o,'FG_upper') if o!='death' else None
            yield [O[o],GN[g][j],ne(a),ci(a,incp=True),ci(fg) if fg is not None else '—',ci(a,'_cca')]
def main_tables():
    a=Book();table1(a,weighted=False)
    cols=['Outcome','Exposure','MICE\nN / events','MICE HR (95% CI), P','MICE sHR (95% CI)','CCA HR (95% CI)']
    for g,lab in [(BASE,'Three-category digestive phenotype'),(FOUR,'Factorial digestive phenotype')]:
        a.block(('Table 2A. ' if g==BASE else 'Table 2B. ')+lab+' and outcomes from 2011 to 2023',cols,effect_rows(g,fig.OUTCOMES),
        ('Reference: no GI. ' if g==BASE else 'Reference: G0, neither GI nor the inflammatory/anemia axis. G1: axis only; G2: GI only; G3: both. ')+MEASURE+' '+NOTE,[1.15,1.12,1,1.64,1.25,1.25],chunk=19)
    flow=one(read('04_flow'),year=2015)
    a.block(f'Table 3A. Repeat-blood trajectories and outcomes after 2015 (mortality MICE N = {flow.mi_time_valid:,})',cols,effect_rows(LM,fig.OUTCOMES),
    'Reference: no Inflamm-GI at either visit. Remitted and new onset refer to changes between 2011 and 2015. '+MEASURE+' '+NOTE,[1.1,1,1.05,1.7,1.33,1.3],chunk=18)
    comps=read('04_MI_components');rows=[]
    for o,z in comps.groupby('outcome'):
        ref=one(z,term='grp1')
        rows.append([O[o],'No GI',ne(ref),f'{ref.ref_n:,.0f} / {ref.ref_events:,.0f}','1.00 (ref.)','1.00 (ref.)'])
        for k in ['grp1','grp2','grp3','grp4','CRP_vs_anemia']:
            r=one(z,term=k);label=COMP[int(k[-1])] if k.startswith('grp') else 'CRP only vs. anemia only'
            rows.append([O[o],label,ne(r),f'{r.group_n:,.0f} / {r.group_events:,.0f}',ci(r,incp=True),ci(r,'_cca',incp=True)])
    a.block('Table 3B. Baseline digestive disease by inflammatory and anemia components',['Outcome','Group or contrast','MICE total N / events','MICE group N / events','MICE HR (95% CI), P','CCA HR (95% CI), P'],rows,'Reference: no GI, except the within-GI contrast between isolated high CRP and isolated anemia. Both markers are required to classify GI-positive participants. High CRP: >3 mg/L or ≥wave-specific P75. WHO anemia: Hb <13 g/dL in men or <12 g/dL in women. '+NOTE,[.85,1.35,.95,.95,1.65,1.65],chunk=12)
    w=read('04_W6_prevalence');z=read('05_baseline_oof_auc');au=read('04_W6_OOF_AUC');rows=[]
    for k,n in W6.items():
        r=one(w,scope='all',year=2011,outcome=k);v=[one(z,outcome=k)]+[one(au,model='joint_CBC',scope='all',origin=o,outcome=k) for o in ['proximal_2015','cumulative_mean']]
        rows.append([n,f'{r.cases:,} / {r.n:,}',*[auc(x) for x in v]])
    a.block('Table 4A. Wave 6 structured self-reports and blood-marker discrimination',['Self-report','Cases / observed','Baseline AUC (95% CI)','2015 AUC (95% CI)','Cumulative AUC (95% CI)'],rows,'QU011 captures self-report, without clinical adjudication. UC, ulcerative colitis; CD, Crohn’s disease; IBD, inflammatory bowel disease. Joint Firth models include log-CRP, Hb, MCV, platelets and demographic/smoking covariates. AUC uses five-fold out-of-fold predictions and conditional DeLong intervals. Samples differ across marker windows. Detailed denominators, proxy rules and purification are in Table S7.')
    sx=read('04_W6_symptom_OR');p=read('04_W6_pure_blood');rows=[]
    for term in ['diarrhea','indigestion','gastritis','antibiotic']:
        rows.append([human(term),'Any IBD, same visit',*[ci(one(sx,outcome='any_ibd',term=term,model=scope),incp=True) for scope in ['all','nonproxy_visits']]])
    for k in ['crp','anemia']:
        rows.append(['Log-CRP' if k=='crp' else 'WHO anemia','Screened UC, 2015 blood',*[ci(one(p,outcome='uc',model=k,scope=sc,year=2015),incp=True) for sc in ['all','nonproxy_visits']]])
    a.block('Table 4B. Symptom co-reporting and screened UC',['Measure','Contrast','All, adjusted OR (95% CI), P','Excluding proxy visits, OR (95% CI), P'],rows,'Symptom models compare qualifying visits with visits from people who never reported IBD and use person-clustered variance. For screened UC, every positive visit must be free of gastritis and recent antibiotics; controls must also meet the screen. Blood-marker comparisons are exploratory.',[1,1.5,2,2])
    rev=read('04_revision_MICE');sh=read('04_revision_shift');rows=[]
    for k,n in fig.OUTCOMES.items():
        par=dict(outcome=k,method=primary(k),term='grp2');r,h=[one(rev,model='revision_'+v,**par) for v in ['raw','harm']];s=one(sh,model='total',**par)
        rows.append([n,ne(r),ci(r),ci(h),f'{s.percent_change:+.2f} ({s.percent_lower:+.2f} to {s.percent_upper:+.2f})'])
    a.block('Table 4C. Effect of retrospective revision on baseline Inflamm-GI',['Outcome','Matched N / events','Prospective HR (95% CI)','Harmonized HR (95% CI)','Relative change, % (95% CI)'],rows,'Each contrast uses identical individuals, follow-up and imputed covariates for both exposure definitions. The reference is no GI under the corresponding coding. The relative change is 100 × (Harmonized HR / prospective HR − 1). Figure 4 separates the two directions of revision.')
    a.save('Manuscript_Tables_PublicationReady.docx')


def supp_tables():
    b=Book();table1(b,weighted=True);flow=read('04_flow');miss=read('04_missingness');diag=read('04_mi_diagnostics')
    rows=[[a.year,f'{a.start:,}',f'{a.typed:,}',f'{a.incomplete_covariates:,}',f'{a.invalid_time_in_complete:,}',f'{a.cca:,}',f'{a.mi_time_valid:,}'] for a in flow.itertuples()]
    b.block('Table S1B. Missingness and recovery of the mortality risk set',['Year','Eligible','Classified','Incomplete covariates','Invalid time in CCA set','CCA N','MICE N'],rows,'Eligibility excludes known baseline cancer. The landmark additionally requires paired blood samples. Multiple imputation preserves original exposures, outcomes and follow-up times.')
    rows=[]
    for k,z in miss.groupby('variable',sort=False):
        vals=[]
        for year in [2011,2015]:
            a=one(z,year=year);v=select(diag,year=year,variable=k)
            vals.extend([f'{a.missing:,} ({a.percent:.2f}%)',f'{a.only_this_missing:,}',f'{v.iloc[0].classical_Rhat:.3f}' if len(v) else '—'])
        rows.append([human(k),*vals])
    b.block('Table S1B (continued). Covariate-level missingness and chain diagnostics',['Covariate','2011 missing','Only item','R̂','2015 missing','Only item','R̂'],rows,'Denominators are all exposure-classifiable participants at each baseline. R̂ summarizes imputed chain means over the final 30 iterations of 20 separate 60-iteration chains. A dash identifies observed covariates. Missingness comparisons cannot establish missing at random.')
    rows=[]
    for r in read('04_missing_groups').itertuples():
        scale=1 if r.variable=='age' else 100
        label={'sex':{'1':'Male','2':'Female'},'mortality':{'0':'Surviving','1':'Died'},'phenotype':dict(enumerate(GN[BASE if r.year==2011 else LM]))}
        lab=(label['phenotype'][int(r.level)] if r.variable=='phenotype' else label.get(r.variable,{}).get(str(r.level),'Age, years'))
        rows.append([r.year,lab,f'{r.complete*scale:.2f}',f'{r.missing*scale:.2f}',f'{r.difference*scale:.2f} ({r.diff_lower*scale:.2f} to {r.diff_upper*scale:.2f})',pval(r.p)])
    b.block('Table S1B (continued). Participants with complete and incomplete covariates',['Year','Characteristic','Complete','Incomplete','Difference (95% CI)','Global P'],rows,'Means for age and percentages for categorical variables. P values test the full distribution. Mortality is an observed proportion without time standardization.')
    d=fig.SC
    for o,label in fig.OUTCOMES.items():
        rows=[]
        for _,r in select(d,outcome=o).iterrows():
            j=int(r.term[-1]);g=COMP[j] if r.model=='components' else GN[LM if r.year==2015 else BASE][j]
            rows.append([TREAT[r.model],g,ne(r),ci(r),pval(r.p)])
        b.block(f'Table S2. Sensitivity specifications for {(label if o in ['adl','iadl','cvd'] else label.lower())}',['Specification','Exposure','N / events','HR (95% CI)','P'],rows,'All estimates are complete-case Model 3 estimates. Care-access models share a common comparison set. The delayed-entry specification requires survival and, for nonfatal outcomes, negative status at Wave 2. Blood weighting uses community clusters. Comparators are no GI or never Inflamm-GI (trajectories). '+NOTE,[2.2,1.4,1,1.3,.7],chunk=24)
    land=read('04_MI_landmark_ref');rows=[]
    group_names=['Both visits G0','Remitted','New onset','Persistent','No GI twice, axis positive ≥1 visit','Other classified never']
    for o in ['death','frailty']:
        ref=one(land,outcome=o,model='clean',term='grp1')
        rows.append([O[o],group_names[0],f'{ref.ref_n:,.0f} / {ref.ref_events:,.0f}','Reference','—','Reference'])
        for j in range(1,6):
            v=one(land,outcome=o,model='clean',term='grp'+str(j))
            old=ci(one(land,outcome=o,model='same_sample_never',term='grp'+str(j))) if j<=3 else '—'
            rows.append([O[o],group_names[j],f'{v.group_n:,.0f} / {v.group_events:,.0f}',ci(v,incp=True),old,ci(v,'_cca')])
    b.block('Table S2 (continued). Changing the 2015 landmark reference group',['Outcome','Trajectory or state','MICE group N / events','MICE HR (95% CI), P vs. double G0','MICE HR vs. pooled never (95% CI)','CCA HR vs. double G0 (95% CI)'],rows,'G0 requires no GI and neither marker at both visits. The axis is high CRP or anemia. The pooled-never comparison uses the identical outcome-specific risk set. The remaining never group includes participants with noninflammatory GI. Unclassifiable never states are excluded.',[.78,1.35,.91,1.57,1.40,1.39])
    cif=read('04_MI_landmark_CIF');rows=[]
    for _,r in cif[cif.time.eq(8)].iterrows():
        rows.append([GN[LM][int(r.group)],int(r.n),int(r.events),int(r.deaths),int(r.at_risk_8),f'{100*r.CIF:.2f}'])
    b.block('Table S2 (continued). Standardized eight-year risk of incident frailty',['2015 trajectory','Baseline risk set','First frailty reports','Competing deaths','Observed at 8 years','8-year CIF (%)'],rows,'Cumulative incidence is standardized to the landmark risk set using covariate-adjusted Fine–Gray models and averaged across 20 imputations. Events use ascertainment upper bounds. Numbers of events cover all available follow-up. The unadjusted four-group Gray test has P '+pval(cif.gray_p.iloc[0])+'.')
    inc=read('04_MI_FI_incidence');sl=read('04_MI_FI_mixed')
    names={'full':'Full (33)','no_cesd':'No depression (27)','no_function':'No ADL/IADL (22)','neither':'Neither domain (16)'}
    for suffix,estimator in [('', 'MICE'),('_cca','CCA')]:
        rows=[]
        for _,r in inc.iterrows():
            j=int(r.term[-1]);v=one(sl,variant=r.model,term=r.term+':time');u=one(sl,variant=r.model,term=r.term)
            rows.append([names[r.model],GN[BASE][j],f'{r["n"+suffix]:,.0f} / {r["events"+suffix]:,.0f}',ci(r,suffix,incp=True),ci(u,suffix,digits=5,incp=True),ci(v,suffix,digits=5,incp=True)])
        b.block('Table S3. Alternative deficit indices and longitudinal FI by '+estimator,['Index (items)','Phenotype','Incident N / events','Threshold HR (95% CI), P','Baseline FI intercept difference (95% CI), P','Annual slope difference (95% CI), P'],rows,'Incident frailty requires FI ≥0.25 and absence of frailty under the same baseline definition. Continuous models include a participant random intercept, time since baseline and a phenotype-by-time interaction, with participant-clustered standard errors. Both differences use no GI as reference.',[1.04,.97,.92,1.28,1.60,1.59])
    adj=read('04_MI_FI_baseline_adjusted');rows=[]
    for _,r in adj.iterrows():
        orig=one(inc,model=r.model,term=r.term)
        rows.append([names[r.model],GN[BASE][int(r.term[-1])],ne(r),ci(orig),ci(r,incp=True),ci(r,'_cca',incp=True)])
    b.block('Table S3 (continued). Adjustment for baseline continuous FI',['Index','Phenotype','MICE N / events','MICE Model 3 HR (95% CI)','MICE Model 3 + FI (95% CI), P','CCA Model 3 + FI (95% CI), P'],rows,'Risk sets require baseline FI <0.25 by the corresponding definition. Adjustment adds the continuous baseline score from the same index. All contrasts compare with no GI.')
    rows=[]
    for _,r in read('04_FI_baseline_distribution').iterrows():
        rows.append([names[r.variant],GN[BASE][int(r.group)],f'{r.n:,.0f}',f'{r["mean"]:.3f} ± {r.sd:.3f}',f'{r["median"]:.3f} [{r.q1:.3f}, {r.q3:.3f}]'])
    b.block('Table S3 (continued). Starting deficit burden below the frailty threshold',['Index','Baseline phenotype','N','Mean ± SD','Median [Q1, Q3]'],rows,'Observed baseline FI among classified participants below 0.25, before outcome-specific follow-up exclusions.')
    rows=[]
    for _,r in read('04_NCO').iterrows():
        j=int(r.term[-1]);rows.append([GN[r.model][j],r.method.replace('FG_upper','Fine–Gray'),ne(r),ci(r,'_cca',incp=True),ci(r,incp=True)])
    b.block('Table S4. Incident hip fracture as a negative-control outcome',['Exposure','Estimator','MICE N / events','CCA effect (95% CI), P','MICE effect (95% CI), P'],rows,MEASURE+' The hip-fracture association may itself reflect frailty or nutrition.')
    rows=[];e=read('04_E_values')
    for (g,o,j),z in e.groupby(['model','outcome','term'],sort=False):
        aa=one(z,analysis='CCA');bb=one(z,analysis='MICE');rows.append([GN[g][int(j[-1])],O[o],ci(bb),f'{aa.E_point_common:.2f} / {aa.E_limit_common:.2f}',f'{bb.E_point_common:.2f} / {bb.E_limit_common:.2f}'])
    b.block('Table S4 (continued). Sensitivity to unmeasured confounding',['Exposure','Outcome','MICE HR (95% CI)','CCA E-values','MICE E-values'],rows,'Entries are point / closest interval-limit E-values using the common-outcome HR-to-RR approximation. A confidence interval spanning one has a limit E-value of one. G1–G3 compare with G0; trajectories compare with never Inflamm-GI.',[1.4,1.3,1.55,1,1])
    d=read('04_MI_subgroups')
    for o in ['death','frailty','iadl','cvd']:
        for suffix,estimator in [('', 'MICE'),('_cca','CCA')]:
            rows=[]
            for k,(label,l0,l1) in fig.STRATA.items():
                for lev,group in enumerate([l0,l1]):
                    v,w=[one(d,outcome=o,model=k,level=lev,term=f'grp{j}') for j in [1,2]]
                    rows.append([label+' · '+group,f'{v["n"+suffix]:,.0f} / {v["events"+suffix]:,.0f}',ci(v,suffix),ci(w,suffix),pval(v['interaction_p'+suffix]),pval(v['interaction_BH_q'+suffix])])
            b.block('Table S5. Effect modification for '+O[o]+' by '+estimator,['Stratum','N / events','Non-Inflamm GI HR (95% CI)','Inflamm-GI HR (95% CI)','Interaction P','BH q'],rows,'Reference: no GI within stratum. MICE counts are rounded means across imputations. MICE interaction P values use a joint two-degree-of-freedom D1 test; CCA uses a Wald test. BH covers all 24 comparisons per analysis. '+NOTE,[1.7,1,1.55,1.55,.7,.7])
    rev=read('04_revision_shift');counts=read('04_revision_counts');rows=[]
    for _,r in counts.iterrows():rows.append([f'{int(r.raw)} → {int(r.harmonized)}',f'{r.n:,}',int(r.flag5),int(r.flag6),int(r.observed_later),int(r.later_positive)])
    b.block('Table S6. Direction of retrospective baseline GI revision',['Raw → revised','People','Flag 5','Flag 6','Later observed','Later positive'],rows,'Counts are among participants without known baseline cancer and with both definitions observed. Flags reflect later interviews revising earlier responses. They cannot distinguish onset, forgotten diagnoses and retrospective correction.')
    rows=[]
    for o in fig.OUTCOMES:
        for j in [1,2]:
            def change(n):
                r=one(rev,model=n,outcome=o,term=f'grp{j}',method=primary(o));return f'{r.percent_change:+.2f} ({r.percent_lower:+.2f} to {r.percent_upper:+.2f})'
            rows.append([O[o],GN[BASE][j],change('total'),change('up_shapley'),change('down_shapley')])
    b.block('Table S6 (continued). Percent shift in hazard ratios',['Outcome','Phenotype','Total shift (95% CI)','No to yes (95% CI)','Yes to no (95% CI)'],rows,'Same-sample MICE. Contributions average the two substitution orders on the log-HR scale; reported percentage changes combine multiplicatively.')
    w=read('04_W6_prevalence');rows=[]
    for _,r in w.iterrows():
        rows.append([SCOPE[r.scope],r.year,W6[r.outcome],f'{r.cases:,} / {r.n:,}',f'{100*r.rate:.2f} ({100*r.lower:.2f}–{100*r.upper:.2f})'])
    b.block('Table S7. Wave 6 structured self-report by proxy rule',['Proxy rule','Blood cohort','Outcome','Cases / observed','Prevalence, % (95% CI)'],rows,'The 2011 cohort includes all baseline blood participants without known cancer, and the 2015 cohort requires paired blood. The proxy rule removes either marked interviews or all people ever flagged. Exact binomial intervals.')
    sx=read('04_W6_symptom_OR');rows=[]
    for k in ['uc','cd','any_ibd']:
        for m in ['constipation','diarrhea','indigestion','gastritis','antibiotic','malnutrition']:
            rows.append([W6[k],human(m),*[ci(one(sx,outcome=k,term=m,model=sc),incp=True) for sc in SCOPE]])
    b.block('Table S7 (continued). Same-visit symptom models',['Outcome','Co-report','All, aOR (95% CI), P','Non-proxy visits','Never proxy'],rows,'Person-clustered multivariable logistic models adjust for co-reported symptoms, age, sex, rurality, interview year and, in the full sample, proxy status. OR, odds ratio.')
    y=read('04_W6_purification');rows=[[SCOPE[r.scope],W6[r.outcome],r.positive,r.gastritis_people,r.antibiotic_people,r.missing_without_flag,r.at_least_one_clean,r.all_positive_visits_clean] for r in y.itertuples()]
    b.block('Table S7 (continued). Screening self-reported UC and IBD',['Proxy rule','Outcome','Positive','Gastritis','Antibiotic','Missing only','Any clean visit','All clean visits'],rows,'The strict screen requires observed absence of both gastritis and recent antibiotic use at every positive visit. The two exclusion reasons may overlap.')
    d=read('04_W6_pure_blood')
    for k in ['uc','any_ibd']:
        rows=[]
        for _,r in select(d,outcome=k).iterrows():
            rows.append([SCOPE[r.scope],r.year,{'crp':'hs-CRP','high_crp':'High hs-CRP','anemia':'Anemia'}[r.model],r.case_value,r.control_value,ci(r,incp=True),f'{r.adjusted_cases}/{r.adjusted_n}'])
        b.block('Table S7 (continued). Screened '+W6[k]+' and blood markers',['Proxy rule','Year','Marker','Cases','Controls','aOR (95% CI), P','Cases/N fitted'],rows,'CRP values are median / 25th / 75th percentile in mg/L. For binary markers, values are positives/observed (%). The CRP OR is per unit natural-log CRP. Firth adjustment includes age, sex, urban/rural status, education and smoking. Selection and sparse case counts limit interpretation.',[1.2,.55,.9,1.2,1.3,1.65,.68])
    au=read('04_W6_OOF_AUC');eff=read('04_W6_OR')
    marker_names={'logCRP':'Log hs-CRP','Hb':'Hb (g/dL)','MCV10':'MCV (10 fL)','PLT50':'Platelets (50 × 10⁹/L)','PHR5':'PHR (5 units)','joint_CBC':'Joint blood panel','joint_PHR':'Joint PHR panel'}
    for origin,title in [('proximal_2015','2015 blood'),('cumulative_mean','cumulative blood')]:
        rows=[]
        for k in W6:
            for m in marker_names:
                rs=[one(au,origin=origin,outcome=k,model=m,scope=sc) for sc in SCOPE]
                rows.append([W6[k],marker_names[m],*[f'{auc(v)}; {v.cases}/{v.n}' for v in rs]])
        b.block('Table S7 (continued). Cross-validated AUC for '+title,['Outcome','Model','All AUC (CI); cases/N','Non-proxy visits','Never proxy'],rows,'Joint CBC comprises log-CRP, Hb, MCV and platelets. The alternative panel uses log-CRP, MCV and platelet/Hb ratio (PHR). AUC includes demographic and smoking predictors. Intervals condition on the fitted fold predictions.',[1,1.4,1.7,1.7,1.7],chunk=14)
        rows=[]
        for (k,m,term),sub in select(eff,origin=origin).groupby(['outcome','model','term']):
            if term not in list(marker_names)[:5]:continue
            rows.append([W6[k],marker_names[m],marker_names[term],*[ci(one(sub,scope=sc),incp=True) for sc in SCOPE]])
        b.block('Table S7 (continued). Blood-marker models for '+title,['Outcome','Model','Coefficient','All aOR (CI), P','Non-proxy visits','Never proxy'],rows,'Odds ratios from adjusted Firth logistic regression. The joint models include all listed blood predictors simultaneously; single-marker models adjust for demographic and smoking predictors.',[.85,1.1,1.1,1.5,1.5,1.5],chunk=20)
    med=read('03_mediation');med=med[med.path.isin(['A','A_famine'])]
    for (path,horizon),sub in med.groupby(['path','horizon_years']):
        rows=[]
        for (o,v),z in sub.groupby(['outcome','variable'],sort=False):
            t,i,p=[one(z,term=s) for s in ['total_RD','joint_indirect_RD','joint_mediated_pct']]
            rows.append([O[o],human(v),ne(t),ci(t,digits=3),ci(i,digits=3,incp=True),ci(p,digits=1)+(' *' if t.total_CI_crosses_zero else '')])
        b.block(f'Table S8. Early-life exposures and {horizon:g}-year outcomes'+(' in famine birth cohorts' if path=='A_famine' else ''),
                ['Outcome','Early exposure','N / events','Total RD (95% CI)','Indirect RD (95% CI), P','Mediated % (95% CI)'],rows,
                'Exploratory additive longitudinal path models use 2011/2015 inflammation–anemia–GI states and fixed-horizon risks after 2015. Intervals use participant bootstrap resampling. RD, absolute risk difference. * Total-effect interval includes zero; the mediated proportion has an unstable denominator. The famine subset includes births during 1942–1962. Interpret individual estimates in the context of multiple comparisons.',[1,1.35,.85,1.55,1.67,1.35],chunk=16)
    b.save('Supplementary_Tables.docx')


def checklist():
    f=read('04_flow').set_index('year')
    items=[
    ('Title and abstract','State that this is a longitudinal CHARLS cohort study, give both time origins and report baseline and landmark estimates with precision.','Figure 1A; Tables 2–3. Add manuscript page and line numbers after drafting.'),
    ('Rationale','How do gastrointestinal disease, inflammation and anemia relate to survival, functional limitations and frailty in older adults?','Introduction; Figure 1C–D frames the distinction between mortality and incident deficits.'),
    ('Objectives','Describe baseline phenotype, factorial contrasts, repeat-blood trajectories and outcome validity. Identify QU011 purification and mediation as exploratory.','Tables 2–4; Tables S7–S8. Do not describe the analyses as preregistered without a dated record.'),
    ('Design','National longitudinal observational cohort with a 2011 baseline and a second time origin at the 2015 repeat blood collection.','Figure 1A; Tables 2–3.'),
    ('Setting','China; 2011 baseline, 2013–2020 follow-up, Wave 6 interviews in 2021–2023 and the 2014 retrospective life-history module.','Cohort report audit/04_master_cohort_report.md; Figure 1A.'),
    ('Participants','Apply interview, age and blood criteria, exclude known baseline cancer, and specify outcome-specific risk sets. No matching of exposed and unexposed groups.','Figure 1A; Table S1B; analysis denominators in Tables 2–3.'),
    ('Variables','Define GI disease, hs-CRP and sex-specific anemia, medication, all endpoints, covariates and effect modifiers. Distinguish incident outcomes from QU011 prevalence.','Tables 1–4; Table S3; audit/fi_item_manifest.csv; Figures 1 and 3.'),
    ('Sources and measurement','Compare blood assays and questionnaire definitions between waves. Describe death ascertainment, standardized IDs and allowable censoring intervals.','audit/blood_and_wave_variable_map.csv; audit/03_qu011_and_diff_audit.md; audit/04_master_cohort_report.md.'),
    ('Bias','Assess missing covariates, access to care, reverse causation, survey weights, retrospective revision, competing death and self-report misclassification.','Figures 2–4; Tables S1–S7.'),
    ('Study size','Use available eligible participants in the audited release. Report counts after exposure classification and model-specific exclusions.','Figure 1A; audit/strobe_flow_counts.json; Table S1.'),
    ('Quantitative variables','Document biomarker units and transformations, P75 and clinical thresholds, FI cutoff and alternative item sets; define spline knots and reference values.','Figures 1B and 2B; Tables 1, 3 and S3; 04_MI_centered_Hb_tests.csv and 03_spline_tests.csv.'),
    ('Statistical methods','Specify Model 3, interactions, MICE with Rubin pooling, censoring and missing-data assumptions, Fine–Gray event-time approximation, IPTW and sensitivity analyses.','Tables 2–3 and S1–S5; results/03_statistical_report.md; results/04_robustness_report.md.'),
    ('Participant flow',f"Baseline {f.loc[2011,'typed']:,} classified, {f.loc[2011,'cca']:,} complete-case deaths-model participants and {f.loc[2011,'mi_time_valid']:,} after covariate imputation; landmark {f.loc[2015,'typed']:,}, {f.loc[2015,'cca']:,} and {f.loc[2015,'mi_time_valid']:,}, respectively.",'Figure 1A; Table S1B. Participant deaths are distinct from losses to follow-up; document any known reasons for nonparticipation.'),
    ('Descriptive data','Report weighted and unweighted baseline characteristics, covariate missingness and follow-up duration.','Table 1; Tables S1A and S1B; numeric lock, followup (last confirmed alive/left bound and first-confirmation upper-bound summary).'),
    ('Outcome data','Report event totals and varying analytical denominators for each disease-free risk set. Report competing death and hip fracture separately.','Tables 2–3 and S4; results/tables/03_model_diagnostics.csv.'),
    ('Main estimates','Show adjusted associations with intervals, absolute counts, referents and follow-up periods. Include age/sex-only and intermediate adjustment results when discussing attenuation.','Tables 2–3; full adjustment sequence in results/tables/03_primary_effects.csv; fixed-horizon risk contrasts in results/tables/03_risk_interaction.csv.'),
    ('Other analyses','Identify prespecified effect modifiers and separate exploratory analyses, including retrospective GI reclassification and childhood exposures.','Figures 2–4 and S1; Tables S2–S8.'),
    ('Key results','Summarize the difference between incident frailty, disability and mortality without inferring a life-expectancy effect.','Figure 1C; Table 2; results/04_robustness_report.md.'),
    ('Limitations','Assess direction and magnitude of selection, misclassification and residual confounding. Discuss sparse UC cases, proxy reporting, retrospective childhood recall, interval observation and missing-data assumptions.','Figures 2–4; Tables S1, S4 and S6–S8.'),
    ('Interpretation','Emphasize associations and uncertainty, alternative definitions, multiple testing and differences between threshold incidence and FI slope. Situate findings in prior studies in the manuscript.','Figures 1–4; Tables S3–S5; Discussion and literature comparison to be added.'),
    ('Generalizability','Discuss the age-eligible Chinese blood-sample cohort, repeat-blood selection, differential follow-up and external validity of unadjudicated QU011 diagnoses.','Figure 1A; Tables 1, S1 and S7; Discussion.'),
    ('Funding','Identify funding of this secondary analysis and of the parent cohort, and describe each funder’s role.','Author confirmation required; no verified secondary-analysis funding declaration in the reviewed results.')]
    lines=['# STROBE cohort checklist — manuscript draft','','Locators refer to generated exhibits and source audits. Final manuscript page and line references, funding, author declarations, and study-specific ethics and data-access statements require author verification. [Official STROBE checklists](https://www.strobe-statement.org/checklists/).','','| Item | Topic | Study-specific reporting | Location or outstanding action |','|---|---|---|---|']
    for i,(a,b,c) in enumerate(items,1):lines.append(f'| {i} | {a} | {b} | {c} |')
    assert len(items)==22
    (R/'STROBE_Checklist_Draft.md').write_text('\n'.join(lines)+'\n')
def lock():
    # Preserve parsed numeric values, keys, units and source hashes. Only aggregate data enter this file.
    sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    data={};schema={}
    for f in sorted(T.glob('[0-9][0-9]_*.csv')):
        d=pd.read_csv(f,low_memory=False,float_precision='round_trip');schema[f.name]={'rows':len(d),'columns':list(d.columns),'sha256':sha(f)}
        if f.stem not in {'04_MI_upgrade_fit_checks','04_mi_trace','04_mi_fit_diagnostics','04_mi_distribution','03_all_coefficients','04_scenario_coefficients','03_risk_logit_coefficients','03_propensity_coefficients','03_mediation_coefficients','04_FI_item_manifest','04_provenance','05_phenotype_density'}:
            data[f.stem]=d.astype(object).where(pd.notna(d),None).to_dict('records')
    books={}
    for version,file in [('03','03_primary_results_summary.xlsx'),('04','04_sensitivity_audit.xlsx')]:
        w=load_workbook(T/file,read_only=True,data_only=True)
        for s in w.sheetnames:
            source=schema[version+'_'+s+'.csv'];sheet=w[s]
            assert list(next(sheet.values))==source['columns'] and sheet.max_row==source['rows']+1,(file,s)
        books[file]={'sha256':sha(T/file),'sheets':w.sheetnames};w.close()
    m=pd.read_parquet(ROOT/'data_derived/charls_gi_inflamm_master.parquet',columns=['flag_main_analysis','gi_pheno_main_2011','visit_lower_2011','death_event','death_t_left','death_t_right','death_time_conflict'])
    m=m[m.flag_main_analysis & m.gi_pheno_main_2011.notna() & m.death_time_conflict.eq(0)].copy()
    left=(m.death_t_left-m.visit_lower_2011).clip(lower=0)
    right=m.death_t_right-m.visit_lower_2011
    keep=(m.death_event.eq(0)&left.gt(0))|(m.death_event.eq(1)&right.gt(left))
    assert keep.sum()==one(read('04_flow'),year=2011).mi_time_valid
    follow={}
    for key,vec in [('confirmed_alive_lower',left[keep]),('death_upper_or_censor',right.where(m.death_event.eq(1),left)[keep])]:
        follow[key]={'n':len(vec),'median_years':vec.median(),'p25_years':vec.quantile(.25),'p75_years':vec.quantile(.75),'total_person_years':vec.sum()}
    headline={}
    for o in fig.OUTCOMES:
        for g,j in [(BASE,1),(BASE,2),(LM,3),(FOUR,3)]:
            v=mi(g,j,o)
            headline[f'{g}/grp{j}/{o}/{primary(o)}']={k:v[k].item() if hasattr(v[k],'item') else v[k] for k in ['n','events','estimate','lower','upper','p']}
    obj={'publication_sources':{'Table 3B and Figure 1D components':'04_MI_components.csv','Table S2 clean reference':'04_MI_landmark_ref.csv','Table S3':['04_MI_FI_incidence.csv','04_MI_FI_mixed.csv','04_MI_FI_baseline_adjusted.csv','04_FI_baseline_distribution.csv'],'Table S5 and Figure S1':'04_MI_subgroups.csv','Figure 2B':['04_MI_landmark_CIF.csv','04_MI_centered_Hb_RCS.csv','04_MI_centered_Hb_tests.csv'],'Figure 3B':['04_W6_OR.csv','04_W6_OOF_AUC.csv','05_baseline_oof_auc.csv']},'mice_specification':{'m':20,'iterations':60,'seed':2026,'diagnostic_tail':30,'peak_chain_mean_Rhat':float(read('04_mi_diagnostics').classical_Rhat.max()),'subgroup_interaction':'D1','Hb_centered':'2015 Hb minus sex-specific WHO cutoff'},'study':'CHARLS GI and inflammation','definition':'N and events are model-specific. HR and OR are ratios. Revision shifts and mediated proportions are percentages. Distinguish people, observations and visits.','strobe_flow':ST,'followup':follow,'headline':headline,'input_workbooks':books,'csv_manifest':schema,'aggregate_results':data}
    path=R/'manuscript_numbers_lock.json';path.write_text(json.dumps(obj,ensure_ascii=False,allow_nan=False,indent=1))
    back=json.loads(path.read_text());assert back['headline']==headline;print(path.relative_to(ROOT),path.stat().st_size)
def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_locked_sources():
    path=R/'manuscript_numbers_lock.json'
    locked=json.loads(path.read_text())
    for group in ['csv_manifest','input_workbooks']:
        for name,metadata in locked[group].items():
            assert sha256(T/name)==metadata['sha256'],f'Locked source mismatch: {name}'
    assert ST==locked['strobe_flow']
    return sha256(path),len(locked['csv_manifest']),len(locked['input_workbooks'])


BRITISH=re.compile(r'\b(?:haemoglobin\w*|haematocrit\w*|anaemia\w*|diarrhoea\w*|(?:standard|harmon|general|summar|emphas)is(?:e[ds]?|ing|ation|ability)|ageing|behaviour\w*|modelling|labelled|centre)\b',re.I)
DOUBLE_DASH=re.compile(r'–-|--')


def preview_and_check(proofdir,locked):
    from collections import Counter
    from xml.etree import ElementTree as ET
    import pymupdf
    from PIL import Image
    names={'Manuscript_Tables_PublicationReady':['1','2A','2B','3A','3B','4A','4B','4C'],
           'Supplementary_Tables':['S1A','S1B',*[f'S{i}' for i in range(2,9)]]}
    paths=[T/(n+'.docx') for n in names]
    subprocess.run(['soffice','--headless','--convert-to','pdf','--outdir',str(proofdir),*map(str,paths)],check=True)
    combined=pymupdf.open();bookmarks=[];sizes=[];pages={};axes={}
    def add(doc,index,title):
        combined.insert_pdf(doc,from_page=index,to_page=index)
        bookmarks.append([1,title,len(combined)])
    def check_words(text,name):
        found=BRITISH.findall(text)
        assert not found,(name,'US spelling',found)
    figures=sorted(fig.OUT.glob('Figure*.pdf'))
    assert len(figures)==5
    for path in figures:
        svg=path.with_suffix('.svg');png=path.with_suffix('.png')
        root=ET.parse(svg);texts=[''.join(e.itertext()) for e in root.findall('.//{*}text')]
        assert texts
        check_words('\n'.join(texts),svg.name)
        for axis in root.findall('.//{*}g'):
            key=axis.get('id','')
            if key in ('hscrp-decimal-axis','cif-decimal-axis','rcs-decimal-axis-1'):
                vals=[''.join(t.itertext()) for group in axis if group.get('id','').startswith('ytick_') for t in group.findall('.//{*}text')]
                assert vals and all(re.fullmatch(r'\d+(?:\.\d+)?',v) for v in vals),(key,vals)
                axes[key]=vals
        if path.name.startswith('Figure_3'):
            assert '2015 WHO anemia prevalence (%)' in texts
        with pymupdf.open(path) as doc:
            assert len(doc)==1
            check_words(doc[0].get_text(),path.name)
            add(doc,0,path.stem.replace('_',' '))
        with Image.open(png) as im:
            assert abs(im.info['dpi'][0]-300)<1
            im.verify()
        sizes.append((path.stem,path.stat().st_size,svg.stat().st_size,png.stat().st_size))
    assert axes['hscrp-decimal-axis'][:3]==['0.1','1','10']
    assert len(axes['cif-decimal-axis'])>=2 and axes['cif-decimal-axis'][0]=='0'
    assert '1.0' in axes['rcs-decimal-axis-1']
    iqr_counts={};examples_seen=set();extra_bookmarks=set()
    for path in paths:
        with zipfile.ZipFile(path) as archive:
            assert archive.testzip() is None
            xml=ET.fromstring(archive.read('word/document.xml'))
            paragraphs=[''.join(n.text or '' for n in e.findall('.//{*}t')) for e in xml.findall('.//{*}p')]
        text='\n'.join(paragraphs);check_words(text,path.name)
        assert not DOUBLE_DASH.search(text),f'Double dash in {path.name}'
        seen=[];tables=Document(path).tables
        with pymupdf.open(proofdir/(path.stem+'.pdf')) as doc:
            assert len(doc)==len(tables),(path.name,'unexpected pagination',len(doc),len(tables))
            for i,page in enumerate(doc):
                visible=page.get_text();heading=re.search(r'(?m)^Table (S?\d+[A-C]?)(?:\.| \(continued\))',visible)
                assert heading and '\ufffd' not in visible and not DOUBLE_DASH.search(visible)
                assert all(page.rect.contains(pymupdf.Rect(w[:4])) for w in page.get_text('words'))
                numeric=Counter(x for row in tables[i].rows for cell in row.cells for x in re.findall(r'\d+',cell.text))
                assert not numeric-Counter(re.findall(r'\d+',visible)),(path.name,i+1,'wrapped or missing number')
                key=heading[1]
                if key in ('1','S1A'):
                    fmt=r'-?(?:\d{1,3}(?:,\d{3})+|\d+)(?:\.\d+)?'
                    # Each real IQR must be one visible line and one unbroken XML cell.
                    lines=[''.join(span['text'] for span in line['spans']).strip() for block in page.get_text('dict')['blocks'] if 'lines' in block for line in block['lines']]
                    for row in tables[i].rows[1:]:
                        for cell in row.cells[1:4]:
                            txt=cell.text
                            if '[' in txt and '%' not in txt:
                                assert re.fullmatch(fr'{fmt} \[{fmt}, {fmt}\]',txt),(key,txt)
                                assert cell._tc.find('.//'+qn('w:noWrap')) is not None
                                assert txt in lines,(key,txt,'rendered IQR wraps')
                                examples_seen.add(txt)
                                iqr_counts[key]=iqr_counts.get(key,0)+1
                if key=='2A':assert not re.search(r'\bG[0-3]\b',visible)
                if key=='2B':assert all('G'+str(v) in visible for v in range(4))
                if key not in seen:
                    seen.append(key);add(doc,i,'Table '+key)
                else:
                    for marker,label in [('Changing the 2015 landmark reference','Table S2 · Double G0 reference'),('Adjustment for baseline continuous FI','Table S3 · Baseline FI adjustment'),('Starting deficit burden','Table S3 · Baseline FI distributions'),('Covariate-level missingness','Table S1B · MICE convergence')]:
                        if marker in visible and label not in extra_bookmarks:
                            add(doc,i,label);extra_bookmarks.add(label)
            pages[path.name]=len(doc)
        assert seen==names[path.stem],(path.name,seen)
    assert len(extra_bookmarks)==4,extra_bookmarks
    assert {'2.97 [1.00, 5.23]','14.5 [11.9, 18.0]','0.99 [0.90, 1.17]','14.7 [11.9, 19.1]'}.issubset(examples_seen)
    assert all(iqr_counts.get(k,0)>0 for k in ('1','S1A'))
    dest=R/'05_publication_preview.pdf'
    combined.set_toc(bookmarks);combined.set_metadata({'title':'CHARLS figures and table previews'})
    tmp=dest.with_suffix('.new.pdf')
    combined.save(tmp,garbage=4,deflate=True);combined.close()
    with pymupdf.open(tmp) as doc:assert doc.get_toc()==bookmarks
    tmp.replace(dest)
    assert check_locked_sources()==locked
    lines=['# CHARLS 投稿图表自检','',f'合订预览共 {len(bookmarks)} 页，包括 5 张完整图及每张独立编号表或子表的首页，另附插补收敛、洁净参照和基线 FI 分析页。PDF 书签可直接定位。','',
           '| 检查项 | 结果 |','|---|---|',
           '| 英美拼写一致性 | 0 处混用。已扫描全部 SVG、图件 PDF 和两份 DOCX 的可见文本。 |',
           '| DOCX 双短横线 | 0 处。两份 Word 文档及其渲染 PDF 均通过连续短横线与负区间连接符的正则检查。 |',
           '| 科学计数法刻度 | 0 处。逐一读取 Figure 1B 和 Figure 2B 三个定制纵轴的 SVG 刻度文本。 |',
           f'| IQR 单元格 | Table 1 共 {iqr_counts["1"]} 格，Table S1A 共 {iqr_counts["S1A"]} 格。XML 格式与 PDF 单行显示均已核验。 |',
           f'| MICE 口径 | 2011 与 2015 各 20 份，60 轮。两年链均值最大 R̂ 为 {read("04_mi_diagnostics").classical_Rhat.max():.4f}。 |',
           '| Figure 2B | 左侧为按 2015 年风险集标准化的衰弱 CIF，右侧为性别校准 Hb 的死亡与衰弱 HR。原 48 项样条检验保留在工作簿。 |',
           '| 实际坐标刻度 | '+'；'.join('、'.join(axes[k]) for k in ['hscrp-decimal-axis','cif-decimal-axis','rcs-decimal-axis-1'])+'。 |',
           '| Figure 3C | 横轴已核验为 2015 WHO anemia prevalence (%)。 |',
           '| 临床小数位 | Table 1 和 Table S1A 使用同一显示规则；分类比例用各自未加权／加权均值换算。 |',
           '| 表格与版面 | 主表 '+str(pages[paths[0].name])+' 页，补充表 '+str(pages[paths[1].name])+' 页。全部页的编号、数字和文字边界已核验。 |',
           f'| 数值来源 | {locked[1]} 份 CSV 和 {locked[2]} 份工作簿的 SHA-256 全部与数值锁定文件一致。 |',
           '','| 图件 | PDF 字节 | SVG 字节 | PNG 字节 |','|---|---:|---:|---:|',
           *[f'| {n} | {p:,} | {s:,} | {g:,} |' for n,p,s,g in sizes],
           '',f'合订预览 SHA-256：{sha256(dest)}',f'数值锁定文件 SHA-256：{locked[0]}','']
    report='\n'.join(lines)
    (R/'05_publication_selfcheck.md').write_text(report,encoding='utf-8')
    print(report)
    upgrade=R/'04b_coherence_upgrade_report.md'
    if upgrade.is_file():
        marker='## 投稿文件核验'
        main=upgrade.read_text(encoding='utf-8').partition(marker)[0].rstrip()
        foot=f'两份 DOCX 的底层 XML 与渲染后的逐行文本均通过核验。未加权与加权基线表分别核对了 {iqr_counts["1"]} 和 {iqr_counts["S1A"]} 个 IQR 单元格，四个指定示例全部一致。图表预览共 {len(bookmarks)} 页。'
        final=main+'\n\n'+marker+'\n\n'+foot+'\n'
        upgrade.write_text(final,encoding='utf-8')
        print(final)


if __name__=='__main__':
    assert (ROOT/'data_derived').is_dir() and (ROOT/'.runtime').is_dir()
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--layout-only',action='store_true',help='Check and retain the existing numbers lock.')
    args=parser.parse_args()
    if not args.layout_only:lock()
    locked=check_locked_sources()
    main_tables();supp_tables();checklist()
    with tempfile.TemporaryDirectory(dir=fig.lib) as tmp:
        preview_and_check(Path(tmp),locked)
