"""CHARLS 独立解压、变量核验和可行性估算；不导出任何个人键。"""
import csv
import os
import re
import shutil
import tempfile
import zipfile
import zlib
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path, PurePosixPath
import numpy as np
import pandas as pd
import pyreadstat as prs

PROJECT=Path(__file__).resolve().parents[1]
ROOT=PROJECT.parent
AUDIT=PROJECT/'audit'
STAGE=PROJECT/'raw_staged'
RAW='CHARLS/Raw data/CHARLS数据库/'
W6='CHARLS/00_2021-2023_Wave6/Raw_Data/'
HARM='CHARLS/09_Harmonized_CHARLS/Raw_Data/'
PACKS=[
 ('2011_blood',RAW+'2011年全国基线调查/Blood_20140429.zip'),
 ('2014_life_history',RAW+'2014年全国追踪调查（生命历程调查）/CHARLS_Life_History_Data.zip'),
 ('2018_wave4',RAW+'2018年全国追踪调查/CHARLS2018r.zip'),
 ('2020_wave5',RAW+'2020年全国追踪调查/CHARLS2020r.zip'),
 *[('2021_2023_wave6',W6+f'CHARLS-W6-{y}.zip') for y in (2021,2022,2023)],
 *[('harmonized',HARM+f'{name}.zip') for name in ('H_CHARLS_D_Data','H_CHARLS_EOL_a','H_CHARLS_LH_a')]
]

def regular_tree(path):
    if path.is_symlink() or not path.resolve().is_relative_to(PROJECT):
        raise ValueError(f'不安全的工程路径 {path}')
    for parent in path.parents:
        if parent==PROJECT: break
        if parent.is_symlink(): raise ValueError(f'链接目录 {parent}')

def staging():
    if not (ROOT/'CHARLS').is_dir(): raise RuntimeError('外接卷未挂载')
    regular_tree(STAGE)
    with (AUDIT/'file_inventory.csv').open(encoding='utf-8-sig') as file:
        inventory={r['relative_path']:int(r['size_bytes']) for r in csv.DictReader(file) if r['role']=='压缩包'}
    plans=[]
    targets=set()
    for group,rel in PACKS:
        path=ROOT/rel
        if path.is_symlink() or path.resolve()!=path or path.stat().st_size!=inventory[rel]:
            raise RuntimeError(f'规范源路径或大小不一致 {rel}')
        with zipfile.ZipFile(path) as z:
            for member in z.infolist():
                part=PurePosixPath(member.filename)
                if part.is_absolute() or '..' in part.parts or '\\' in member.filename or (member.external_attr>>16)&0o170000==0o120000:
                    raise ValueError(member.filename)
                if member.is_dir(): continue
                dest=STAGE/group/part
                regular_tree(dest)
                if str(dest).casefold() in targets: raise ValueError('包成员重名')
                targets.add(str(dest).casefold())
                plans.append((path,member,dest))
    needed=sum(m.file_size for _,m,d in plans if not d.exists())
    if shutil.disk_usage(ROOT).free < needed+64*1024**2: raise RuntimeError('空间不足')
    for path,m,dest in plans:
        dest.parent.mkdir(exist_ok=True,parents=True)
        if dest.exists():
            if not dest.is_file() or dest.stat().st_size!=m.file_size: raise ValueError(f'已有文件冲突 {dest}')
            crc=0
            with dest.open('rb') as f:
                for block in iter(lambda:f.read(1<<20),b''): crc=zlib.crc32(block,crc)
            if crc!=m.CRC: raise ValueError(f'已有文件校验失败 {dest}')
            continue
        with zipfile.ZipFile(path) as z, z.open(m) as src, dest.open('xb') as dst:
            try:
                shutil.copyfileobj(src,dst,1<<20)
                if dst.tell()!=m.file_size: raise ValueError('长度错误')
            except BaseException:
                dst.close()
                dest.unlink()
                raise
    return [d for _,_,d in plans if d.suffix.lower()=='.dta']

def raw(year,folder,name):
    base=next((ROOT/RAW).glob(f'{year}年*'))
    return base/folder/name

DEM11=raw(2011,'household_and_community_questionnaire_data','demographic_background.dta')
HEALTH={2011:DEM11.with_name('health_status_and_functioning.dta'),
        2013:raw(2013,'CHARLS2013_Dataset','Health_Status_and_Functioning.dta'),
        2015:raw(2015,'CHARLS2015r','Health_Status_and_Functioning.dta'),
        2018:STAGE/'2018_wave4/Health_Status_and_Functioning.dta',
        2020:STAGE/'2020_wave5/Health_Status_and_Functioning.dta'}
for year in [2021,2022,2023]:
    HEALTH[year]=STAGE/f'2021_2023_wave6/CHARLS-W6-{year}/Health_Status_and_Functioning.dta'
B11=STAGE/'2011_blood/Blood_20140429.dta'
B15=raw(2015,'Blood_20190620','Blood.dta')
D=STAGE/'harmonized/H_CHARLS_D_Data.dta'
EOL=D.with_name('H_CHARLS_EOL_a.dta')
HLH=D.with_name('H_CHARLS_LH_a.dta')
LH=STAGE/'2014_life_history'
E13=HEALTH[2013].with_name('Exit_Interview.dta')
E20=HEALTH[2020].with_name('Exit_Module.dta')

@lru_cache(None)
def meta(f):
    return prs.read_dta(f,metadataonly=True)[1]

def read(f,cols,**opts):
    return prs.read_dta(f,usecols=list(dict.fromkeys(cols)),disable_datetime_conversion=True,**opts)[0]

def normalized(series):
    s=series.astype('string').str.strip()
    if not s.str.fullmatch(r'[0-9]{11,12}').fillna(False).all():
        raise ValueError('个人 ID 含空值或异常格式')
    return s.where(s.str.len()==12,s.str[:9]+'0'+s.str[-2:])

def frame(f,cols=()):
    d=read(f,['ID',*cols])
    d.index=pd.Index(normalized(d.pop('ID')),name='ID')
    if not d.index.is_unique: raise ValueError(f'同一文件个人键重复 {f}')
    return d

def ids(f):
    return set(frame(f).index)

def numeric(s):
    return pd.to_numeric(s,errors='coerce').astype('Float64')

def pct(n,d):
    return f'{100*n/d:.2f}%' if d else '—'

def group_year(f):
    return int(f.parent.name[-4:]) if f.parent.name.startswith('CHARLS-W6') else int(f.parent.name[:4]) if f.parent.name!='harmonized' else '整合'

class Report:
    def __init__(self):
        self.lines=['# CHARLS 全波次可行性审计','']
    def section(self,title,cols,rows):
        def cell(x):
            return str(x).replace('|','\\|').replace('\n',' ')
        self.lines.extend(['## '+title,'','| '+' | '.join(cols)+' |','|'+'|'.join('---' for _ in cols)+'|'])
        for row in rows:
            if len(row)!=len(cols): raise ValueError(f'表格列数: {title}')
            self.lines.append('| '+' | '.join(map(cell,row))+' |')
        self.lines.append('')
    def render(self):
        return '\n'.join(self.lines)+'\n'

BLOOD=[
 ('白细胞','qc1_vb002','bl_wbc','10⁹/L（千/µL）'),('血红蛋白','qc1_vb004','bl_hgb','g/dL'),
 ('红细胞压积','qc1_vb005','bl_hct','%'),('平均红细胞体积','qc1_vb006','bl_mcv','fL'),
 ('血小板','qc1_vb009','bl_plt','10⁹/L'),('尿素氮','newbun','bl_bun','mg/dL'),
 ('血糖','newglu','bl_glu','mg/dL'),('肌酐','newcrea','bl_crea','mg/dL'),
 ('总胆固醇','newcho','bl_cho','mg/dL'),('甘油三酯','newtg','bl_tg','mg/dL'),
 ('HDL-C','newhdl','bl_hdl','mg/dL'),('LDL-C','newldl','bl_ldl','mg/dL'),
 ('高敏 C 反应蛋白','newcrp','bl_crp','mg/L'),('糖化血红蛋白','newhba1c','bl_hbalc','%'),
 ('尿酸','newua','bl_ua','mg/dL'),('胱抑素 C','cystatinc','bl_cysc','mg/L'),
 ('个人 ID','ID','ID','字符'),('血检权重','bloodweight','Blood_weight','权重'),
 ('空腹标志','qc1_va003','bl_fasting','分类编码')]
MAP=[]
def add(f,year,topic,cols,note='',unit=''):
    m=meta(f)
    for v in cols:
        if v not in m.column_names: raise KeyError((f.name,v))
        levels=' / '.join(f'{k}={val}' for k,val in m.variable_value_labels.get(v,{}).items() if not isinstance(k,str))
        MAP.append(dict(section='变量',topic=topic,wave=year,file=str(f.relative_to(ROOT)),variable=v,
                        label=m.column_names_to_labels[v] or '',value_labels=levels,unit=unit,
                        variable_2011='',variable_2015='',note=note))
def blood_mapping(rep):
    assert {x[1] for x in BLOOD}==set(meta(B11).column_names)
    for topic,a,b,u in BLOOD:
        for y,f,v in [(2011,B11,a),(2015,B15,b)]:
            note=('2011 标签仅写 MCV；按血常规惯用单位及同尺度 2015 标签标注' if a=='qc1_vb006' and y==2011 else '两期血检标签与发布说明')
            add(f,y,topic,[v],note,u)
            MAP[-1].update(section='血检配对',variable_2011=a,variable_2015=b)
    add(B15,2015,'甘油三酯截顶标志',['bl_top_coding_tg'],'2015 专有辅助项，2011 无对应列')
    rep.section('血检逐项映射（含 2011 文件的全部列）',['项目','2011 原名','2015 原名','两期单位／类型'],BLOOD)
    rep.section('血检单位依据',['项目','核验依据'],[
        ['CBC','2011 Blood Data Users’ Guide 表 4（PDF 第 19 页）列出 WBC、Hb、HCT、PLT 的尺度。MCV 在 2011 标签及表中未印单位，此处使用常规 fL，与 2015 标签及数值量级一致。'],
        ['hs-CRP','2011 血检指南 PDF 第 8、12 页及 2015 血检发布说明 PDF 第 2 页确认高敏检测；两期数据标签为 mg/L。'],
        ['其他','生化量采用文件变量标签。2015 另有 bl_top_coding_tg，标记甘油三酯是否顶码至 500；未给 2011 人工添加对应列。']])

def grade_gi(year):
    f=HEALTH[year]
    direct={2020:'da003_10_'}.get(year,'da011_10_' if year>2020 else 'da007_10_')
    if year==2011: return numeric(frame(f,[direct])[direct].map({1:1,2:0}))
    cmp='da010_w2_2_10_' if year<=2018 else 'da002_10_' if year==2020 else 'da012_10_'
    cols=[direct,cmp]
    if year in (2013,2015):
        cols+=['da007_w2_2_10_','da007_w2_1_10_','zda007_10_']
    d=frame(f,cols)
    status=pd.Series(pd.NA,index=d.index,dtype='Float64')
    if year in (2013,2015):
        status.loc[d['zda007_10_'].eq(1)&d['da007_w2_1_10_'].eq(1)]=1
        status.loc[d['zda007_10_'].eq(2)&d['da007_w2_1_10_'].eq(2)]=1
    status.loc[d[cmp].isin([1,2,3])]=1
    if year==2018: status.loc[d[cmp].eq(99)]=0
    if year in (2013,2015):
        status=numeric(d['da007_w2_2_10_'].map({1:1,2:0})).combine_first(status)
    return numeric(d[direct].map({1:1,2:0})).combine_first(status)

def combine_years(values):
    # 同一波多个年份归作一次随访，有任一次肯定回答计为阳性。
    return pd.concat(values,axis=1).max(axis=1,skipna=True).astype('Float64')

def build_map(rep):
    coverage=[]
    for y in [2018,2020,2021,2022,2023]:
        f=HEALTH[y]; cog=f.with_name('Cognition.dta' if y==2018 else 'Cognition_Depression.dta') if y!=2020 else f
        gi,cmp=('da007_10_','da010_w2_2_10_') if y==2018 else ('da003_10_','da002_10_') if y==2020 else ('da011_10_','da012_10_')
        med=['da010_w4_10__s1','da010_w4_10__s2'] if y==2018 else [] if y==2020 else ['da021_10_']
        adl=list(range(10,16)) if y==2018 else [1,3,5,7,9,11]
        iadl=list(range(16,21)) if y==2018 else [12,14,16,18,20,22]
        cv=[gi.replace('_10_',f'_{n}_') for n in [7,8]]
        dep=9 if y==2018 else 16 if y==2020 else 51
        codes=lambda p,ns:[f'{p}{i:03}' for i in ns]
        add(f,y,'医生诊断慢性胃／其他消化病',[gi,cmp,'zdisease_10_'],'疾病编号10排除肿瘤、癌症；比较题1–3表明仍承认病史')
        if med:add(f,y,'消化病用药',med,'2018 选项1中药、2西药；Wave 6 为是否药物治疗')
        else: MAP.append(dict(section='可用性',topic='消化病用药',wave=y,file=str(f.relative_to(ROOT)),variable='',note='主访未见疾病编号10的用药题'))
        add(cog,y,'CES-D 10 项',codes('dc',range(dep,dep+10)),'含希望、快乐两个正向条目')
        add(f,y,'ADL',codes('db',adl));add(f,y,'IADL',codes('db',iadl))
        add(f,y,'心脏病／卒中',cv+[cmp.replace('_10_',f'_{n}_') for n in (7,8)],'疾病编号7／8；含同波病情追问')
        add(cog,y,'衰弱相关组件',codes('dc',[dep+3,dep+9]),'费力／提不起劲；组件不等于完整衰弱表型')
        if y==2018:add(f,y,'衰弱相关组件',['db003','db004'],'自报活动能力')
        if y>=2021:add(f,y,'近3个月消化疾病具体选项',['qu011_s4','qu011_s5'],'分别为克罗恩病、溃疡性结肠炎；0 未选，4／5 选中')
        death='Sample_Infor.died；无独立 Exit 表' if y==2018 else 'Exit_Module；Sample_Infor.died' if y==2020 else '整波死亡标志在 2023 包 Sample_Infor；本包无独立 Exit 表'
        coverage.append([y,f'{gi} / {cmp}','、'.join(med) or '主访未见病种专属用药题',f'dc{dep:03}–dc{dep+9:03}',
                         '/'.join(codes('db',adl)),'/'.join(codes('db',iadl)), '/'.join(cv),death])
    rep.section('逐年结局与用药字段',['年份','GI 诊断／追问','GI 用药','CES-D 10','ADL','IADL','心脏病／卒中','死亡／Exit'],coverage)
    rep.section('衰弱字段可行性',['波次','核实结果'],[
        ['2018','未发现现成衰弱总分。db003/db004 为步行／起立困难；Cognition.dc012/dc018 提供耗竭相关条目。'],
        ['2020','未发现现成衰弱总分。dc019/dc025 可作耗竭条目，ADL/IADL 可作缺陷累积指标的部分输入。'],
        ['2021–2023','各年 dc054/dc060 可作耗竭条目。所列组件不足以直接判定完整 Fried 表型。']])
    for y in (2011,2013,2015):
        add(HEALTH[y],y,'原始 GI 诊断与跳题',['da007_10_']+(['da007_w2_1_10_','da007_w2_2_10_','zda007_10_','da010_w2_2_10_'] if y>2011 else []))
    for w in range(1,5):
        add(D,[2011,2013,2015,2018][w-1],'Harmonized 常规随访',[f'inw{w}',f'r{w}iwstat',f'r{w}digeste',f'r{w}digestf',f'r{w}rxdigest_c',f'r{w}rxdigest',f'r{w}cesd10'])
    add(D,'W1–W4','年龄、性别与死亡',['r1agey','r1iwy','ragender','ID_w1','radyear','radmonth'])
    add(DEM11,2011,'原始出生年及历法',['ba002_1','ba003'],'仅用于年龄缺失敏感性')
    add(EOL,2013,'退出访谈与死亡时间',['inw2xt','raxyear','raxmonth','radage','racod_c'])
    add(D,'W1–W4','童年健康',['rahltcom','ramischlth'])
    add(HLH,2014,'生命史整合',['rLHiwy','rachchlt','ramischlth','rachhospital','rachhospital3','rachvaccine'])
    add(LH/'Health_History.dta',2014,'童年健康',['hs002'])
    fm=LH/'Family_Information.dta'
    food=[c for c in meta(fm).column_names if c=='c3_a' or c.startswith('c3_b') or c in ('c4','c7')]
    add(fm,2014,'童年缺粮／家庭挨饿',food,'C3_a 指17岁前；C4 等家庭经历要分别解释')
    water=['ac029a','ac029a_1','ac029b','ac029b_1','ac029c','ac029c_1']
    add(LH/'Residence.dta',2014,'清洁自来水、抽水厕所、独用厕所',water,'1 按起始年，2 出生前已有，3 至今没有；结合出生年构造童年暴露')
    for f,y in [(E13,2013),(E20,2020)]:add(f,y,'退出访谈死亡年月',['exb001_1','exb001_2'])
    for f,y in [(LH/'Sample_Infor.dta',2014),(HEALTH[2015].with_name('Sample_Infor.dta'),2015),
                (HEALTH[2018].with_name('Sample_Infor.dta'),2018),(E20.with_name('Sample_Infor.dta'),2020),
                (HEALTH[2023].with_name('Sample_Infor.dta'),'2021–2023')]:add(f,y,'样本死亡状态',['died','iyear'],'iyear 为访谈年，不能代替死亡年')
    rep.section('Harmonized 与生命史覆盖',['资料','调查范围','死亡证据','童年健康、营养、饮水与卫生'],[
        ['H_CHARLS_D_Data','W1–W4：2011、2013、2015、2018','r1iwstat–r4iwstat：5 本波死亡、6 此前死亡；radyear/radmonth 为部分人的死亡年月','rahltcom、ramischlth。r#toilta 表示如厕能力，不能当作厕所设施。'],
        ['H_CHARLS_EOL_a','仅 W2（2013 退出访谈），inw2xt','raxyear/raxmonth、radage、racod_c；年份可早于访谈年','死亡专题库'],
        ['H_CHARLS_LH_a','2014 专访，用 rLHiwy 核实','生命历程受访者库','rachchlt、ramischlth、rachhospital、rachhospital3、rachvaccine；本次未识别与原始饮水／厕所题等价的整合字段。'],
        ['2014 生命历程原始表','2014，回顾此前经历','Sample_Infor.died 区分死亡名册与实际受访','Health_History.hs002；Family_Information.c3_a 和 c3_b 分龄缺粮，c4 家庭挨饿；Residence.ac029a/b/c 及对应 _1 起始年。'],
        ['题本依据','2014 生命历程问卷 PDF 第 8、49 页；2020 英文问卷 PDF 第 34、56 页；Wave 6 2021 英文问卷 PDF 第 92–93、135 页；三年中文问卷 PDF 第 117–118 页','Sample_Infor.died 为状态；退出表／EOL 才提供具体死亡年月','饮水／厕所记录为自出生以来的首次使用史，可结合出生年判断指定年龄时是否已使用。']])
TEXT=re.compile(r'溃疡性结肠炎|结肠炎|克罗恩|(?<![a-zA-Z0-9])(?:IBD|UC)(?![a-zA-Z0-9])|ulcerative colitis|crohn',re.I)
def text_scan(f,strings):
    if not strings:return 0,Counter(),set()
    with f.open('rb') as stream: hdr=stream.read(35)
    legacy=not hdr.startswith(b'<') or b'<release>117' in hdr
    hits=0;terms=Counter();names=set()
    chunk=max(128,min(5000,100000//len(strings)))
    for offset in range(0,meta(f).number_rows,chunk):
        d=read(f,strings,row_offset=offset,row_limit=chunk,encoding='ISO-8859-1' if legacy else None)
        seen=set()
        for c in strings:
            for i,v in enumerate(d[c]):
                if not isinstance(v,str) or not v:continue
                vs=[v]
                if legacy and not v.isascii():
                    b=v.encode('latin1')
                    vs=[b.decode(codec,errors='replace') for codec in ('utf-8','gb18030','big5')]
                match={m.group().casefold() for t in vs for m in TEXT.finditer(t)}
                if match:
                    seen.add(i);terms.update(match);names.add(c)
        hits+=len(seen)
    return hits,terms,names

def format_ids(s):
    count=Counter()
    for v in s:
        if pd.isna(v) or not str(v).strip(): name='缺失'
        else:
            t=str(v).strip()
            name=f'{len(t)}位数字' if re.fullmatch(r'[0-9]+',t) else f'{len(t)}位非纯数字'
        count[name]+=1
    return '、'.join(f'{k}×{n}' for k,n in sorted(count.items()))

def file_summary(paths):
    table=[]; texts=[]
    for f in sorted(paths):
        m=meta(f);cols=[k for k in ('ID','householdID','communityID') if k in m.column_names]
        small=read(f,cols)
        assert len(small)==m.number_rows
        masks=[format_ids(small[k]) if k in cols else '无该键' for k in ('ID','householdID','communityID')]
        y=group_year(f); scan=y in (2018,2020,2021,2022,2023)
        strings=[k for k,t in m.readstat_variable_types.items() if t in ('string','string_ref')]
        if scan:
            hits,terms,names=text_scan(f,strings)
            texts.append((y,hits))
            detail='；'.join(sorted(names))+' '+'、'.join(f'{k}×{n}' for k,n in terms.items()) if hits else '—'
        else:hits='—';detail='—'
        table.append([str(f.relative_to(STAGE)),m.number_rows,*masks,len(strings) if scan else '—',hits,detail])
    return table,texts

def demographics(year):
    if year==2011:return DEM11
    return HEALTH[year].with_name('Demographics.dta' if year>=2021 else 'Demographic_Background.dta')

def disease_data():
    status={y:grade_gi(y) for y in HEALTH}
    status['W6']=combine_years([status[y] for y in (2021,2022,2023)])
    return status

def census(rep,status):
    base=ids(DEM11);b11=ids(B11);b15=ids(B15)
    h=frame(D,['ID_w1','r1agey','r1iwy','ragender','inw1','r1digeste','r2digeste','r3digeste','r4digeste'])
    cross=h.ID_w1.str.len().eq(11)
    assert (normalized(h.loc[cross,'ID_w1']).to_numpy()==h.index[cross].to_numpy()).all()
    d=read(DEM11,['ID','householdID']);assert (d.ID.str.slice(stop=9)==d.householdID).all()
    eligible=base&b11&set(h.index[(numeric(h.r1agey)>=45).fillna(False)&h.inw1.eq(1)])
    repeat=eligible&b15
    available=set(h.index[numeric(h.r1agey).notna() & h.inw1.eq(1)])
    demo={y:ids(demographics(y)) for y in (2020,2021,2022,2023)}
    wave6=set.union(*(demo[y] for y in (2021,2022,2023)))
    life=frame(LH/'Sample_Infor.dta',['died'])
    living=set(life.index[life.died.eq(0)])
    life_detail=set.union(*(ids(f) for f in sorted(LH.glob('[!.]*.dta')) if f.name!='Sample_Infor.dta'))
    rep.section('跨模块交集（唯一受访者）',['来源／目标','来源或目标总人数','∩2011 人口学','∩2011 血检','∩分析基线'],[
        [name,len(target),len(target&base),len(target&b11),len(target&eligible)] for name,target in [
            ('2011 人口学',base),('2011 血检',b11),('2015 血检',b15),('2014 生命史在世名册',living),
            ('2014 生命史至少一个实质访谈模块',life_detail),('2014 生命史全名册（含死亡）',set(life.index)),
            ('2020 主访人口学',demo[2020]),*[(f'Wave 6 {y} 主访人口学',demo[y]) for y in (2021,2022,2023)],
            ('Wave 6 三个年份人口学并集',wave6)]])
    rep.section('分析人群形成',['步骤','人数','说明'],[
        ['2011 人口学且有血检',len(base&b11),'基线两份原始文件个人键一致'],
        ['年龄缺失或无整合基线访谈',len((base&b11)-available),'以 Harmonized r1agey（访谈时周岁）、inw1 界定'],
        ['基线年龄小于45岁',len((base&b11&available)-eligible),'按受访年龄筛选'],
        ['基线年龄≥45岁且有血检',len(eligible),'后文“全队列”与基线分层主分母'],
        ['上述基线且有2015血检',len(repeat),'2015 复测分层分母；按人链接，不要求两次指标均非缺失'],
        ['2011 键规则核验',int(cross.sum()),'H_CHARLS_D 中全部非空11位 ID_w1 均以第9位后插0精确复原12位 ID；2011人口学家庭号亦逐行与个人号前9位一致'],
        ['Wave 6 重复名额',sum(len(demo[y]) for y in (2021,2022,2023))-len(wave6),'三个年度文件人数之和减去并集；同一波不计作三次独立随访']])
    unknown=(base&b11)-available
    birth=numeric(frame(DEM11,['ba002_1']).ba002_1).reindex(sorted(unknown))
    yeardiff=numeric(h.r1iwy).reindex(birth.index)-birth
    extra=set(yeardiff.index[yeardiff.ge(45).fillna(False)])
    rep.section('年龄缺失敏感性（主分析保持访谈周岁标准）',['项目','人数','解释'],[
        ['访谈周岁不可用但有原始出生年及访谈年',int(yeardiff.notna().sum()),'ba002_1 与 r1iwy；出生年可能按农历填写'],
        ['若缺失周岁时放宽为访谈年减出生年≥45，新增',len(extra),'年份差不是已满周岁；其中年差恰为45者 '+str(int(yeardiff.eq(45).sum()))+' 人'],
        ['放宽后基线／其中双期血检',f'{len(eligible|extra)} / {len((eligible|extra)&b15)}','仅示入组口径敏感性，后续主分析均使用严格周岁队列']])
    audit=[]
    for i,y in enumerate((2011,2013,2015,2018),1):
        hv=numeric(h[f'r{i}digeste'])
        a,b=status[y].align(hv,join='inner')
        ok=a.notna()&b.notna()
        audit.append([y,int(a.notna().sum()),int(b.notna().sum()),int(ok.sum()),int((a[ok]!=b[ok]).sum())])
    rep.section('原始问卷与整合口径对照（仅共同 ID）',['波次','原始本波状态可判','整合 ever 可判','双方可判','其中不一致'],audit)
    return base,b11,b15,eligible,repeat,h

def layers(rep,status,eligible,repeat,h):
    results=[];detail=[];thresholds=[]
    wavecols=[2011,2013,2015,2018,2020,'W6']
    hist=pd.concat([status[y].rename(y) for y in wavecols],axis=1)
    for y,sample,f,cr,hg in [(2011,eligible,B11,'newcrp','qc1_vb004'),(2015,repeat,B15,'bl_crp','bl_hgb')]:
        index=pd.Index(sorted(sample))
        gi=status[y].reindex(index)
        vals=frame(f,[cr,hg]).reindex(index)
        crp=numeric(vals[cr]);hb=numeric(vals[hg]);sex=numeric(h.ragender.reindex(index))
        assert (crp.dropna()>0).all() and (hb.dropna()>0).all()
        anemia=(hb<(sex.map({1:13,2:12}).astype('Float64'))).astype('boolean')
        q=float(crp.quantile(.75))
        high3=crp.gt(3); highq=crp.ge(q);high=high3|highq
        positive=gi.eq(1);n=len(index)
        thresholds.append([y,n,int(crp.notna().sum()),f'{q:.5g}',int(hb.notna().sum()),int(anemia.notna().sum())])
        def row(label,mask,domain=None):
            domain=pd.Series(True,index=index) if domain is None else domain.fillna(False)
            obs=mask[domain].dropna()
            num=int(obs.sum())
            results.append([y,label,num,pct(num,n),len(obs),pct(num,len(obs)),int(domain.sum()-len(obs))])
        row('无慢性消化病',gi.eq(0));row('有慢性消化病',positive)
        results.append([y,'GI 状态缺失',int(gi.isna().sum()),pct(int(gi.isna().sum()),n),n,pct(int(gi.isna().sum()),n),'—'])
        row('GI＋CRP >3 mg/L',high3,positive);row('GI＋CRP ≥本波 P75',highq,positive)
        row('GI＋高炎症（>3 或 ≥P75）',high,positive)
        row('GI＋WHO 贫血',anemia,positive)
        row('Inflamm-GI：GI＋（高炎症或贫血）',high|anemia,positive)
        row('敏感性：GI＋（CRP >3 或贫血）',high3|anemia,positive)
        hh=hist.reindex(index);yes=hh.eq(1).fillna(False)
        seen=hh.notna().sum(axis=1)
        twice=yes.sum(axis=1)>=2
        adjacent=(yes & yes.shift(1,axis=1,fill_value=False)).any(axis=1)
        for lab,cond,den in [
            ('所有可见随访，≥2个不同波阳性',twice,seen>=2),
            ('本波GI阳性且至少另一个波次阳性',positive.fillna(False)&twice,positive.fillna(False)&(seen>=2)),
            ('至少两个相邻调查波阳性',adjacent,(hh.notna() & hh.notna().shift(1,axis=1,fill_value=False)).any(axis=1))]:
            num=int(cond.sum());detail.append([y,lab,num,n,pct(num,n),int(den.sum()),pct(num,int(den.sum()))])
        ig=(positive & (high|anemia)).fillna(False)
        obs=ig&(seen>=2);num=int((ig&twice).sum())
        detail.append([y,'本波Inflamm-GI且至少另一个波次GI阳性',num,n,pct(num,n),int(obs.sum()),pct(num,int(obs.sum()))])
        if y==2015:
            by15=hh[[2011,2013,2015]]
            a=(by15.eq(1).sum(axis=1)>=2);den=by15.notna().sum(axis=1)>=2
            detail.append([y,'截至2015年已报告≥2波',int(a.sum()),n,pct(int(a.sum()),n),int(den.sum()),pct(int(a.sum()),int(den.sum()))])
    rep.section('分层的实验室分母',['年份','人群','有效CRP','P75（mg/L）','有效Hb','Hb及性别可判'],thresholds)
    rep.section('基线及复测分层（未加权）',['年份','分层','人数','占本年全组','可判分母¹','占可判分母','域内不可判'],results)
    rep.section('重复报告消化病',['分组','定义','人数','全组','占全组','有足够观测的分母','占该分母'],detail)

def incidence(rep,status,eligible):
    baseline=set(status[2011].index[status[2011].eq(0).fillna(False)]) & eligible
    risk=baseline.copy(); rows=[]; annual=[]; evidence=[]; ever_valid=set()
    for y in (2013,2015,2018,2020,'W6'):
        s=status[y]; obs=risk&set(s.dropna().index)
        pos=risk&set(s.index[s.eq(1).fillna(False)])
        ever_valid|=baseline&set(s.dropna().index)
        if y=='W6':
            rest=risk.copy()
            for t in (2021,2022,2023):
                sub=status[t]; a=rest&set(sub.index[sub.eq(1).fillna(False)])
                annual.append([t,len(rest&set(sub.dropna().index)),len(a)])
                rest-=a
            assert len(risk-rest)==len(pos)
        direct=set()
        for t in ((2021,2022,2023) if y=='W6' else (y,)):
            cols=['da007_10_','da007_w2_2_10_'] if t in (2013,2015) else ['da007_10_' if t==2018 else 'da003_10_' if t==2020 else 'da011_10_']
            d=frame(HEALTH[t],cols)
            direct.update(d.index[d.eq(1).any(axis=1)])
        evidence.append([y,len(pos),len(pos&direct),len(pos-direct)])
        rows.append([y,len(risk),len(obs),len(risk)-len(obs),len(pos),pct(len(pos),len(obs)),len(baseline)-len(risk)+len(pos)])
        risk-=pos
    rep.section('基线明确无 GI 者的随访首次阳性',['波次','未曾观察到阳性','本波有可判记录','本波无可判记录','首次阳性','占本波可判','累计首次阳性'],rows)
    rep.section('首次阳性的问卷证据',['波次','全部首次阳性','本波至少一项医生诊断题明确答是','仅依据病情比较或历史核实'],evidence)
    rep.section('Wave 6 首次阳性的年度分布',['访谈年度','进入当年且当年可判','首次阳性'],annual)
    rep.section('首次事件覆盖',['基线明确无 GI','至少一次随访可判','全程无可判随访','累计首次阳性','占曾有可判随访'],[
        [len(baseline),len(ever_valid),len(baseline-ever_valid),len(baseline-risk),pct(len(baseline-risk),len(ever_valid))]])
    return baseline

def mortality(rep,base,eligible,repeat,h):
    e=frame(EOL,['inw2xt','raxyear','raxmonth'])
    direct={'2013 Exit_Interview':ids(E13),'2013 Harmonized EOL：inw2xt=1':set(e.index[e.inw2xt.eq(1)]),'2020 Exit_Module':ids(E20)}
    more={'2013 Verbal_Autopsy':ids(E13.with_name('Verbal_Autopsy.dta'))}
    for f,y in [(LH/'Sample_Infor.dta',2014),(HEALTH[2015].with_name('Sample_Infor.dta'),2015),
                (HEALTH[2018].with_name('Sample_Infor.dta'),2018),(E20.with_name('Sample_Infor.dta'),2020),
                (HEALTH[2023].with_name('Sample_Infor.dta'),'Wave 6')]:
        s=frame(f,['died']).died;more[f'{y} 名册 died=1']=set(s.index[s.eq(1)])
    v=frame(D,['radyear',*[f'r{i}iwstat' for i in range(1,5)]])
    more['Harmonized D：任一 iwstat=5/6 或有效死亡年']=set(v.index[v.filter(like='iwstat').isin([5,6]).any(axis=1)|numeric(v.radyear).between(1900,2023).fillna(False)])
    strict=set.union(*direct.values());all_dead=strict.union(*more.values())
    rep.section('死亡记录逐来源与去重总数',['证据','全文件唯一ID','∩2011人口学','∩年龄≥45基线血检全队列','∩2015复测组²'],[
        [k,len(s),len(s&base),len(s&eligible),len(s&repeat)] for k,s in [*direct.items(),('仅 Exit/EOL 并集',strict),*more.items(),('全部死亡证据并集',all_dead)]])
    rows=[]
    for name,f,year,month in [('2013 Exit',E13,'exb001_1','exb001_2'),('EOL',EOL,'raxyear','raxmonth'),('2020 Exit',E20,'exb001_1','exb001_2'),('Harmonized D',D,'radyear','radmonth')]:
        d=frame(f,[year,month]).reindex(sorted(eligible))
        valid=numeric(d[year]).between(1900,2023).fillna(False);mon=numeric(d[month]).between(1,12).fillna(False)
        rows.append([name,year,month,int(valid.sum()),int((valid&mon).sum())])
    rep.section('基线队列的死亡时间可用性（各表相互重叠）',['来源','死亡年','死亡月','有有效年','年月均有效'],rows)

def structured(rep,eligible,repeat):
    sets=[];rows=[]
    for y in (2021,2022,2023):
        d=frame(HEALTH[y],['qu011_s4','qu011_s5'])
        valid=set(d.index[d.qu011_s4.isin([0,4])&d.qu011_s5.isin([0,5])])
        cd=set(d.index[d.qu011_s4.eq(4)]); uc=set(d.index[d.qu011_s5.eq(5)])
        sets.append((valid,cd,uc))
        rows.append([y,len(valid),len(cd),len(uc),len(cd&uc),len(cd|uc),len(eligible&uc),len(repeat&uc)])
    valid,cd,uc=(set.union(*(a[i] for a in sets)) for i in range(3))
    rows.append(['Wave 6 去重并集',len(valid),len(cd),len(uc),len(cd&uc),len(cd|uc),len(eligible&uc),len(repeat&uc)])
    rep.section('Wave 6 结构化 UC／克罗恩病选项（与开放文本分开计数）',['年份','两题均有效','克罗恩病','溃疡性结肠炎','两者均选³','任一','UC∩基线队列','UC∩双期分析组'],rows)

def main():
    paths=staging()
    rep=Report()
    status=disease_data()
    base,b11,b15,eligible,repeat,h=census(rep,status)
    layers(rep,status,eligible,repeat,h)
    incidence(rep,status,eligible)
    mortality(rep,base,eligible,repeat,h)
    structured(rep,eligible,repeat)
    inventory,text=file_summary(paths)
    rep.section('开放文本结果',['年份','扫描 DTA 数','含关键词的文件行数合计'],[
        [y,sum(t==y for t,n in text),sum(n for t,n in text if t==y)] for y in [2018,2020,2021,2022,2023]])
    rep.section('统计口径与可解释范围',['项目','执行定义'],[
        ['基线和复测','主分析限 2011 年人口学已访、有血检且 r1agey≥45；2015 仅取其中复测者。分层为未加权人数。首张交集表同时给出不设年龄或基线血检限制的结果。'],
        ['GI 定义','医生诊断胃或其他消化系统疾病（排除肿瘤、癌症），与 IBD、具体药物使用分别编码。2011 da007_10_：1是、2否。'],
        ['2013/2015 跳题','优先本波 da007_10_，其次 da007_w2_2_10_ 的明确是／否。否则病情比较1–3、核实同意既往阳性，或明确否认既往阴性记阳性；无肯定证据不补值。'],
        ['2018/2020/W6 跳题','优先医生诊断1/2，否则以病情比较1–3确认阳性。2018 比较题99为“从未患有”，记阴性；2020/W6 比较题99否认上访记录，仅有新的明确答复才判定本波。以诊断及病情题为准，用药题不改写诊断。预载值本身不代表本波观察。未回溯改写基线。'],
        ['¹ 分层分母','一般 GI 行以全组有 GI 答案者为可判分母；GI 合并表型行限 GI 阳性且相应指标可判者，同时给出占全组比例。Q4 使用本年分析组全部非缺失 CRP 的未加权 P75（线性插值，含并列），高炎症用 >3 或 ≥P75 的并集。'],
        ['贫血与或条件','男性 Hb<13、女性 Hb<12 g/dL；性别取 ragender 的1男2女。合并表型任一条件阳性即为阳性，两项明确阴性才为阴性，其他为未知。未额外排除 CRP>10。'],
        ['重复／持续','≥2波为不同调查波的肯定报告；另列相邻两波。中间未访不算阴性。含未来访谈的计数属事后描述，不作为基线可知暴露。'],
        ['首次阳性','基线明确阴性者，按原始问卷本波报告首次转阳计一次；分母为尚无阳性且本波有可判记录者。间隔漏访可后续重新进入观测。包括纠正既往记录；不能确定真实发病日。该比例未作生存或竞争风险校正。'],
        ['² 死亡','退出记录按受访者键计，EOL 限 inw2xt=1；同一人跨库、跨年仅计一次。另列样本名册和整合状态扩大捕获的总数。复测列表示与复测者的交集，未建立2015年后死亡风险集。缺乏死亡年／月者可计数，不能直接用于精确生存时间。'],
        ['³ Wave 6','同一轮分三个年度文件；并集按人去重。“两者均选”的并集行为该波曾报告过两项。QU011 是近3个月症状或被医生告知的病种，多选；qu011_s4=4、qu011_s5=5，0为未选。不是病历确认或终生患病率。'],
        ['开放文本','遍历所列新波次每个 DTA 的全部原始字符串列（含标识符）；仅导出聚合。中文匹配结肠炎、溃疡性结肠炎、克罗恩，另查独立缩写 IBD/UC 及英文 ulcerative colitis、Crohn。忽略英文大小写。数字选项、变量标签不计入文本命中。每行最多计一次。'],
        ['ID／家庭级数据','个人键按字符串保留前导零，11位键在第9位后插0，12位原样。家庭级文件保留家庭键，不强行制造个人 ID。'],
    ])
    blood_mapping(rep);build_map(rep)
    rep.section('规范源包与隔离路径',['规范源（相对外接卷）','raw_staged 内模块','DTA 数','原包字节'],[
        [rel,module,len([n for n in members(ROOT/rel) if n.lower().endswith('.dta')]),(ROOT/rel).stat().st_size] for module,rel in PACKS])
    rep.section('新解压文件逐表核验',['raw_staged 内路径','原始行数','个人 ID','家庭 ID','社区 ID','扫描字符列数','文本命中行','命中列／词'],inventory)
    body=rep.render()
    fields='section topic wave file variable label value_labels unit variable_2011 variable_2015 note'.split()
    for name in ('blood_and_wave_variable_map.csv','02_full_wave_feasibility.md'):regular_tree(AUDIT/name)
    with tempfile.NamedTemporaryFile('w',encoding='utf-8-sig',newline='',dir=AUDIT,delete=False) as tmp:
        w=csv.DictWriter(tmp,fieldnames=fields);w.writeheader();w.writerows(MAP)
    os.replace(tmp.name,AUDIT/'blood_and_wave_variable_map.csv')
    with tempfile.NamedTemporaryFile('w',encoding='utf-8',dir=AUDIT,delete=False) as tmp:tmp.write(body)
    dest=AUDIT/'02_full_wave_feasibility.md'
    os.replace(tmp.name,dest)
    print(dest.read_text(encoding='utf-8'),end='')

def members(f):
    with zipfile.ZipFile(f) as z:return z.namelist()

if __name__=='__main__':main()
