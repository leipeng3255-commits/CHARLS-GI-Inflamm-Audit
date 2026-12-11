import os, sys
"""A. 队列生成前的问卷和跨波整合机制审计。只读打开调查文件。"""
import importlib
import os
import re
import tempfile
import zipfile
from pathlib import Path
import numpy as np
import pandas as pd

b=importlib.import_module('01b_stage_archives_and_feasibility')
P=b.PROJECT
A=b.AUDIT
ST=b.STAGE
Y=(2011,2013,2015,2018,2020,2021,2022,2023)
H=b.HEALTH

def inputs():
    if not (b.ROOT/"CHARLS").is_dir():raise RuntimeError("Missing private CHARLS archive")
    prev=(A/'02_full_wave_feasibility.md').read_text()
    mapping=pd.read_csv(A/'blood_and_wave_variable_map.csv')
    assert '11417' in prev and mapping.query("section=='血检配对'").variable_2011.nunique()==19
    return mapping

def data(f,cols=(),**options):
    d=b.read(f,['ID',*cols],**options)
    assert d["ID"].is_unique
    d['ID']=b.normalized(d.ID)
    assert d["ID"].is_unique
    return d.set_index('ID')

def join(left,right,how='left'):
    left=left.reset_index();right=right.reset_index()
    assert left["ID"].is_unique and right["ID"].is_unique
    df=left.merge(right,on='ID',how=how,validate='one_to_one',sort=False)
    assert df["ID"].is_unique
    return df.set_index('ID')

def cohort():
    h=data(b.D,['r1agey','ragender','inw1'])
    linked=join(join(data(b.DEM11),data(b.B11),'inner'),h)
    assert len(linked)==11847
    known=linked.inw1.eq(1)&linked.r1agey.notna()
    base=linked.loc[known & (linked.r1agey>=45)].copy()
    assert (~known).sum()==84 and (known & (linked.r1agey<45)).sum()==346 and len(base)==11417
    return base

def flag(values,yes,no):
    return values.map({yes:True,no:False}).astype('boolean')

def any_wave(series):
    mat=pd.concat(series,axis=1).astype('Float64')
    return mat.max(axis=1).astype('boolean')

def wave6():
    annual={}
    parts=[]
    for y in Y[-3:]:
        f=H[y];cols=[f'qu011_s{i}' for i in range(1,8)]
        d=data(f,[*cols,'da011_10_','da021_10_','proxy'])
        for i,v in enumerate(cols,1):assert set(d[v].dropna().unique())<={0,i}
        assert not (d.qu011_s7.eq(7)&d[cols[:6]].gt(0).any(axis=1)).any()
        x=pd.DataFrame(index=d.index)
        x['uc']=flag(d.qu011_s5,5,0);x['cd']=flag(d.qu011_s4,4,0)
        x['any_ibd']=x.uc|x.cd
        x['direct']=flag(d.da011_10_,1,2)
        x['gi']=b.grade_gi(y).astype('boolean');x['med']=flag(d.da021_10_,1,2)
        for g in ('uc','cd','any_ibd'):
            for key,mask in [('raw',x.direct),('diag',x.gi),('med',x.med),('both_raw',x.direct&x.med),('both',x.gi&x.med)]:
                x[g+'_'+key]=x[g]&mask
        annual[y]=x
        parts.append([y,len(x),int(x.any_ibd.notna().sum()),int(x.any_ibd.isna().sum()),int((x.any_ibd.notna()&x.gi.eq(False)).sum()),int((x.any_ibd.notna()&d.proxy.eq(1)).sum())])
    out=pd.DataFrame({col:any_wave([d[col] for d in annual.values()]) for col in x})
    assert int(out.any_ibd.sum())==417
    return out,annual,parts

BLOOD_NAMES=['wbc','hb','hct','mcv','plt','bun','glu','crea','tc','tg','hdl','ldl','crp','hba1c','ua','cysc','id','blood_weight','fasting']
def labs(year,base,mapping):
    raw={}
    for name,(label,a,c,u) in zip(BLOOD_NAMES,b.BLOOD,strict=True):
        rows=mapping[(mapping.section=='血检配对')&(mapping.variable_2011==a)&(mapping.wave.astype(str)==str(year))]
        assert len(rows)==1
        if name!='id':raw[rows.iloc[0].variable]=name
    f=b.B11 if year==2011 else b.B15
    d=data(f,list(raw)).rename(columns=raw).reindex(base.index)
    d=d.apply(pd.to_numeric,errors='coerce').astype('Float64')
    d['anemia']=(d.hb<base.ragender.map({1:13,2:12}).astype('Float64'))
    d['high_crp']=(d.crp>3)|(d.crp>=d.crp.quantile(.75))
    return d

def atomic_text(path,txt):
    b.regular_tree(path)
    with tempfile.NamedTemporaryFile('w',encoding='utf8',dir=path.parent,delete=False) as f:f.write(txt)
    os.replace(f.name,path)

def pdf_section(year,lang):
    fn=f'CHARLS_W6_Questionnaire_{year}_{lang}.pdf'
    f=next((b.ROOT/'CHARLS').rglob(fn))
    try:
        import pymupdf
    except ImportError:
        import subprocess,json
        reader=Path(os.environ.get("CHARLS_MODEL_PYTHON",sys.executable))
        code="import sys,pymupdf,json; print(json.dumps([' '.join(p.get_text().split()) for p in pymupdf.open(sys.argv[1])]))"
        pages=json.loads(subprocess.check_output([reader,'-c',code,str(f)]))
    else:
        with pymupdf.open(f) as doc:pages=[' '.join(p.get_text().split()) for p in doc]
    ix=next(i for i,t in enumerate(pages) if ('DA127 How many' in t if lang=='en' else 'DA127 [XRName]' in t))
    end=next(i for i,t in enumerate(pages[ix:],ix) if re.search(r'QU012 (In the past|近)',t))
    text=' '.join(pages[ix:end+1])
    text=text[text.index('DA127 How many' if lang=='en' else 'DA127 [XRName]'):]
    text=re.sub(r'\d+ CHARLS Wave 6 QUESTIONNAIRE 20\d\d|D HEALTH STATUS AND FUNCTIONING \d+|\d+ 中国健康与养老追踪调查（CHARLS）20\d\d 追访问卷|D 健康状况与功能 \d+','',text)
    qu=re.search(r'QU011 (In the past|近).*?(?=\[conflict)',text).group()
    return fn,ix+1,end+1,text,qu

def pct(s):
    n=s.notna().sum()
    return f'{int(s.sum())}/{n} ({s.mean()*100:.1f}%)' if n else '0/0'

def main():
    mapping=inputs();base=cohort(); rep=b.Report();rep.lines=['# QU011 与 Harmonized 消化病机制审计','']
    w,annual,parts=wave6()
    docs=[]; stems=[];options=[]
    for y in Y[-3:]:
        bylang={}
        for lang in ['cn','en']:
            fn,a,z,whole,qu=pdf_section(y,lang)
            docs.append((y,lang,fn,a,z,whole)); pieces=re.split(r' (?=[1-7]\. )',qu)
            assert len(pieces)==8
            bylang[lang]=pieces
        stems.append([y,bylang['cn'][0],bylang['en'][0]])
        m=b.meta(H[y])
        for i in range(1,8):
            v=f'qu011_s{i}';options.append([y,v,bylang['cn'][i],bylang['en'][i],m.column_names_to_labels[v],str(m.variable_value_labels[v])])
    rep.section('题干与回忆期',['年度','中文原文','英文原文'],stems)
    rep.section('选项与交付文件编码',['年度','列','中文','英文','DTA 标签','数值标签'],options)
    rep.section('提问对象与跳转',['核验','结果'],[
        ['D 健康状况与功能 → DA 营养状况','主流程进入该节的受访者。该节从 DA127 开始，口腔问题的分支仅控制 QS013 的追问，然后经 QT011 到 QU011、QU012。流程图未给 QU011 设置已有消化病、用药、年龄或限自答的额外前置筛选。'],
        ['代理与漏答','D 模块设代理模式；下表核验实际有答案的人群。缺失仅表示未取得可用答案，不能反推一定未被问。选项7与前六项互斥。'],
        ['资料','各年中英文 DA 营养状况流程图及题本见附录；本题为近3个月症状或被医生告知的疾病，与病历确认及终生患病史不同。']])
    rep.section('实际答题范围',['年度','健康表','IBD可判','不可判','可判且慢性GI阴性','可判且D代理模式=1'],parts)
    cross=[]
    for g in ['uc','cd','any_ibd']:
        mask=w[g].fillna(False);sub=w[mask]
        cross.append([g,len(sub),*[pct(any_wave([x[g+'_'+k].where(x[g].fillna(False)) for x in annual.values()]).reindex(sub.index)) for k in ['raw','diag','med','both_raw','both']]])
    rep.section('有 IBD 报告者的同访谈共现',['组','去重人数','da011直接是','含病史核实的GI','da021用药','直接诊断且用药','核实GI且用药'],cross)
    rep.lines+=['先在同一次访谈内求交，再跨三年按人取并；各格为阳性人数/该联合指标可判人数。UC、CD 可重叠。','']
    hist=pd.concat([b.grade_gi(y) for y in Y[:5]],axis=1)
    multi=(hist.eq(1).sum(axis=1)>=2).astype('boolean').where(hist.notna().sum(axis=1)>=2)
    bl={y:labs(y,base,mapping) for y in (2011,2015)}
    paired=base.index.intersection(data(b.B15).index);assert len(paired)==7423
    groups={'UC':w.uc,'CD':w.cd,'任一IBD':w.any_ibd,'非IBD且GI':~w.any_ibd&w.gi,'非IBD且无GI':~w.any_ibd&~w.gi}
    rows=[]
    for cohort_name,idx,year in [('基线',base.index,2011),('双期',paired,2011),('双期',paired,2015)]:
        for name,mask in groups.items():
            ix=idx.intersection(mask.index[mask.fillna(False)]);d=bl[year].reindex(ix)
            med=[]
            for v in ('crp','hb','mcv','plt','wbc'):
                s=d[v].dropna();p=s.quantile([.25,.5,.75])
                med.append(f'{p.iloc[1]:.2f} [{p.iloc[0]:.2f}, {p.iloc[2]:.2f}] ({len(s)})' if len(s) else '—')
            rows.append([cohort_name,year,name,len(ix),*med,pct(d.high_crp),pct(d.anemia),pct(multi.reindex(ix))])
    rep.section('回溯血检描述：中位数 [P25, P75]（有效人数）',['队列','检测年','Wave 6组','人数','hs-CRP mg/L','Hb g/dL','MCV fL','PLT 10⁹/L','WBC 10⁹/L','高炎症','贫血','2011–2020 ≥2波GI'],rows)
    rep.lines+=['比较组限 QU011 有效且 UC/CD 均未选，依同波核实的慢性 GI 区分。高炎症为 >3 mg/L 或达到当年分析组 P75；贫血按性别阈值。描述性比较受末次应答及生存选择影响。','']
    rep.lines+=['以2011基线血检看，后来报告任一IBD者的hs-CRP中位数为0.88 mg/L，非IBD消化病组为0.91，无消化病组为1.01。三组贫血比例分别为11.3%、12.0%、11.7%。2011–2020至少两波报告GI的比例分别为68.3%、83.4%、14.0%。这些组以末次问卷定义，早年血检不能确认或排除个体的UC/CD。','']
    tab=[];flags=[];missing=[];routes=[]
    dozip=b.ROOT/b.HARM/'H_CHARLS_D_do_file.zip'
    with zipfile.ZipFile(dozip) as z:do=z.read(z.namelist()[0]).decode('utf8',errors='replace').splitlines()
    for wave,y in enumerate(Y[:4],1):
        c=f'r{wave}digeste';fc=f'r{wave}digestf'
        raw=b.grade_gi(y);d=data(b.D,[c,fc]).reindex(raw.index)
        # 上次报告的分母为两个文件的共同 ID。
        raw=raw[raw.index.isin(data(b.D).index)];d=d.reindex(raw.index)
        tagged=b.read(b.D,['ID',c],user_missing=True).set_index('ID')[c].reindex(raw.index)
        for a in (0,1,None):
            am=raw.isna() if a is None else raw.eq(a).fillna(False)
            tab.append([y,'缺失' if a is None else a,*[int((am&m).sum()) for m in (d[c].eq(0),d[c].eq(1),d[c].isna())]])
        for a,hval in ((0,1),(1,0)):
            mask=raw.eq(a).fillna(False)&d[c].eq(hval);sub=d.loc[mask,fc]
            flags.append([y,f'{a}→{hval}',len(sub),*[int(sub.eq(k).sum()) for k in [0,2,3,4,5,6]],int(sub.isna().sum())])
        if y>2011:
            preload='zdisease_10_' if y==2018 else 'zda007_10_'
            q=data(H[y],[preload,'da010_w2_2_10_','da007_10_']).reindex(raw.index)
            for old,new in [(0,1),(1,0)]:
                mask=(raw.eq(old)&d[c].eq(new)).fillna(False);g=q.loc[mask]
                routes.append([y,f'{old}→{new}',len(g),int(g[preload].eq(1).sum()),int(g.da010_w2_2_10_.eq(99).sum()),
                               int((g[preload].eq(1)&g.da010_w2_2_10_.eq(99)).sum()),int(g.da007_10_.notna().sum())])
        missing.append([y,str(tagged[d[c].isna()].fillna('系统缺失').value_counts().to_dict())])
    rep.section('共同ID上的完整交叉表',['年份','原始前瞻','整合否','整合是','整合缺失'],tab)
    rep.section('双方非缺失但不一致：按 r#digestf 追踪',['年','原始→整合','人数','0未标争议','2上期否改是','3上期是改否仍否','4上期是改否现是','5后波否改是','6后波是改否','无标志'],flags)
    rep.section('差异记录的原始路由证据（各列可重叠）',['年','原始→整合','记录数','访前载入既往有病','本波比较答99','载入有病且本波答99','直接题非空'],routes)
    rep.section('整合缺失类型',['年','特殊缺失代码与人数'],missing)
    rep.section('生成机制与主分析',['资料定位','核实结果'],[
        ['官方 H_CHARLS_D_do_file.do，行6940–6955、8940–8990、10861–10898','2011 首先按原问卷1/2生成；后波在报告与先前回答冲突时直接 replace 先前波次的 digeste，标志5/6是后波修订的直接证据。'],
        ['2013/2015','还使用 preload 和本波核实。2015 的后续赋值可由 zda007_10_=1 覆盖本波结果；部分生命史新入组者特殊缺失 .x。缺失另列，不能解释双方都非缺失的差异。'],
        ['2018','先处理99（从未患过），之后 zdisease_10_=1 可覆盖为是。不可把无修订标志的差异全部归给后波回填。'],
        ['主分析','采用逐访谈原始答复及当时核实信息，保留否认、跳题和未知的区别，不用未来调查重新定义基线；整合 ever 和修订标志可作为敏感性口径。']])
    assert any('digeste = 0 if preload == 1' in line for line in do)
    # 问卷附录保留每个年度两种语言的营养状况子模块。
    for y,lang,fn,a,z,whole in docs:
        rep.lines += [f'### {y} {lang} 营养状况子模块原文','',f'{fn}，PDF 第 {a}–{z} 页。','',whole,'']
    dest=A/'03_qu011_and_diff_audit.md';atomic_text(dest,rep.render());print(dest.read_text(),end='')

if __name__=='__main__':main()

