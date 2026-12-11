#!/usr/bin/env python3
"""只读审计。使用工程所在挂载卷，输出位于工程的 audit 子目录。
依赖 pyreadstat、openpyxl、python-calamine、scipy。rg 可加速大型 CSV 的零命中验证。
无参数重新清点全盘。--use-inventory 接续同一次清点；--retry-failed 复查异常并重建报告。
"""
import csv
import itertools
import math
import os
import re
import stat
import subprocess
import shutil
import sys
from collections import Counter, defaultdict
from pathlib import Path



PROJECT = Path(__file__).resolve().parents[1]
ROOT = PROJECT.parent
OUT = PROJECT / "audit"
EXT = set(".dta .sav .csv .xlsx .zip .rar .pdf .txt".split())
WAVES = ("2011", "2013", "2015", "2018", "2020")
ARCH = {".zip", ".rar"}
TOPICS = {
    "消化道及就医用药": r"digest|stomach|bowel|colitis|ulcer|intestin|gastro|da007|da011|消化|胃|肠|结肠|溃疡|腹泻|便血|住院|用药|hospitali[sz]|inpatient|medication|diarrh",
    "炎症、贫血与代谢": r"crp|wbc|plt|hgb|mcv|hct|cysc|glu|hba1c|hbalc|hdl|ldl|crea|(?<![a-z])(?:hb|tg|tc|ua|bun)(?![a-z])|c.reactive protein|white blood cell|platelet|h[ae]+moglobin|h[ae]+matocrit|corpuscular volume|cystatin|triglyceride|cholesterol|uric acid|urea nitrogen|糖化血红蛋白|血红蛋白|血小板|白细胞|血糖|胆固醇|尿酸|肌酐|胱抑素",
    "多维结局与生命历程": r"ces[ _-]?d|depress|adl|iadl|cognit|grip|frailty|death|died|deceased|exit|famine|childhood|water|toilet|hygiene|抑郁|认知|握力|衰弱|死亡|饥荒|童年|饮水|厕所|卫生",
}
THEMES = {k: re.compile(v, re.I) for k, v in TOPICS.items()}
CASE = re.compile(r"溃疡性结肠炎|结肠炎|溃结|克罗恩|炎症性肠病|美沙拉嗪|柳氮磺吡啶|(?<![A-Za-z0-9])(?:ibd|uc)(?![A-Za-z0-9])|mesalazine|colitis|crohn", re.I)
FIELDS = ["relative_path","size_bytes","extension","charls","wave","module","role","metadata_status","data_rows","string_columns","text_status","text_rows_scanned","hit_rows","hit_cells","hit_columns","note"]
DICT = ["relative_path","charls","wave","module","variable","variable_label","theme","rows_assessed","missing_n","missing_rate"]
errors = []
profiles = {}
sources = {}


def classify(path, ext):
    s = str(path).lower()
    name = path.name.lower()
    charls = bool(re.search(r"charls|中国健康与养老追踪",s))
    wave = ""
    module = "其他／未识别"
    if charls:
        match = re.search(r"(?<!\d)(2008|2011|2012|2013|2014|2015|2018|2020|202[1-3])(?:年|[_ -]*(?:wave|life|pilot|charls))", s)
        if not match:
            match = re.search(r"(?<!\d)(2008|2011|2012|2013|2014|2015|2018|2020|202[1-3])(?!\d)",s)
        wave = match[1] if match else ""
        later = re.search(r"(?:w6|wave6)[-_a-z]*?(202[1-3])",name)
        if later:
            wave = later[1]
        harmon = bool(re.search("harmonized|h_charls",s))
        tags = []
        if harmon:
            tags.append("Harmonized CHARLS")
            if re.search(r"_lh_|life.history",name):
                wave = "2014"
        if wave == "2014" or re.search(r"_lh_|life.history|生命历程",name):
            tags.append("生命历程")
        if re.search(r"blood|血检|血液",name) or "/blood_" in s:
            tags.append("血检")
        if re.search(r"exit|mortality|death|autopsy|end.of.life|_eol_|死亡|退访",name):
            tags.append("死亡／退访")
        module = "；".join(tags) if tags else ("主问卷波次" if wave in WAVES else "其他 CHARLS")
    role = ("压缩包" if ext in ARCH else "文档" if ext in {".pdf",".txt"} else "数据表")
    if ext in {".csv",".xlsx"} and re.search(r"manifest|inventory|checklist|archive_audit|去重记录|access_lists",s):
        role = "索引／清单"
    if name.startswith("._"):
        role = "系统伴随文件"
    return {"charls":"是" if charls else "否","wave":wave,"module":module,"role":role}


def inventory():
    rows = []
    def inaccessible(e):
        errors.append((os.path.relpath(e.filename, ROOT), type(e).__name__))
    for folder, dirs, files in os.walk(ROOT/"CHARLS", onerror=inaccessible, followlinks=False):
        base = Path(folder)
        dirs[:] = sorted(d for d in dirs if base / d != PROJECT and not (base / d).is_symlink())
        for fn in sorted(files):
            path = base / fn
            ext = path.suffix.lower()
            if ext not in EXT:
                continue
            rel = path.relative_to(ROOT)
            r = dict.fromkeys(FIELDS, "")
            r.update(relative_path=str(rel),extension=ext,**classify(rel,ext))
            try:
                st = path.lstat()
                r["size_bytes"] = st.st_size
                if not stat.S_ISREG(st.st_mode):
                    r["role"] = "非普通文件（未跟随）"
            except OSError as e:
                inaccessible(e)
                r["role"] = "无法访问"
            rows.append(r)
    return sorted(rows,key=lambda r:r["relative_path"])


def write_csv(path, fields, rows):
    with path.open("w",encoding="utf-8-sig",newline="") as f:
        w = csv.DictWriter(f,fields)
        w.writeheader()
        w.writerows(rows)


def blank(v):
    return v is None or (isinstance(v, str) and not v.strip()) or (isinstance(v,float) and math.isnan(v))


def key_source(r):
    name = Path(r["relative_path"]).stem.lower()
    if r["charls"] != "是" or r["wave"] not in WAVES:
        return None
    return {"demographic_background":"人口学","health_status_and_functioning":"健康","blood":"血检"}.get(name)


def mask(v):
    if blank(v):
        return "缺失"
    s = str(v).strip()
    return f"{len(s)}位数字" if re.fullmatch("[0-9]+", s) else f"{len(s)}位其他格式"


def idl_save(r, path):
    # IDL 与 SPSS 共用 .sav 扩展名。顶层对象作为单位，递归检查字符串成员。
    import numpy as np
    from scipy.io import readsav
    def strings(v):
        if isinstance(v,bytes):
            yield legacy_text(v.decode("latin1"))
        elif isinstance(v,str):
            yield v
        elif isinstance(v,np.void) and v.dtype.names:
            for name in v.dtype.names:
                yield from strings(v[name])
        elif isinstance(v,np.ndarray) and v.dtype.kind in "OVSU":
            for item in v.flat:
                yield from strings(item)
    r["role"]="IDL 科学数组"
    values=readsav(path,python_dict=True)
    hits=cells=fields=0
    matched=[]
    for name,value in values.items():
        checked=False
        matches=0
        for txt in strings(value):
            checked=True
            matches+=bool(CASE.search(txt))
        fields+=checked
        if matches:
            hits+=1
            cells+=matches
            matched.append(name)
    r.update(metadata_status="成功",data_rows=len(values),string_columns=fields,text_status="已全扫" if fields else "无字符列",
             text_rows_scanned=len(values) if fields else 0,hit_rows=hits,hit_cells=cells,hit_columns="；".join(matched),
             note="IDL Save 科学数组；以顶层对象和字符串元素计数")


def stata_spss(r, dictionary):
    import pyreadstat as prs
    path = ROOT / r["relative_path"]
    read = prs.read_dta if r["extension"] == ".dta" else prs.read_sav
    with path.open("rb") as f:
        marker = f.read(32)
    if r["extension"]==".sav" and marker.startswith(b"SR\0"):
        return idl_save(r,path)
    legacy = r["extension"] == ".dta" and (not marker.startswith(b"<") or b"<release>117" in marker)
    encodings = ["ISO-8859-1"] if legacy else [None,"GB18030","ISO-8859-1"]
    for i,enc in enumerate(encodings):
        try:
            return read_stat(r, dictionary, path, read, enc)
        except (prs.ReadstatError,UnicodeError) as e:
            if i == len(encodings)-1 or not re.search(r"encod|convert|string|decode|character",str(e),re.I):
                raise


def legacy_text(value):
    if not value or value.isascii():
        return value
    raw = value.encode("latin1")
    for codec in ("utf-8","gb18030","big5"):
        try:
            return raw.decode(codec)
        except UnicodeError:
            continue
    return value


def contains_case(value, legacy):
    if not isinstance(value,str):
        return False
    if not legacy or value.isascii():
        return bool(CASE.search(value))
    raw = value.encode("latin1")
    # 容许同一旧版 DTA 混用字节编码，避免一个坏字节遮住其余可识别文本。
    return any(CASE.search(raw.decode(codec,errors="replace")) for codec in ("utf-8","gb18030","big5"))


def read_stat(r, dictionary, path, read, enc):
    opts = dict(encoding=enc,disable_datetime_conversion=True,output_format="dict")
    _, m = read(str(path),metadataonly=True,**opts)
    r.update(metadata_status="成功",data_rows=m.number_rows)
    if enc:
        r["note"] = f"读取编码 {enc}"
    raw_legacy = enc == "ISO-8859-1"
    if raw_legacy:
        r["note"] = "旧编码保留字节，逐项核对 UTF-8/GB18030/Big5"
    labels = {c:(legacy_text(v) if raw_legacy else v) or "" for c,v in m.column_names_to_labels.items()}
    strings = [c for c,t in m.readstat_variable_types.items() if t in ("string","string_ref")]
    r["string_columns"] = len(strings)
    themes = {}
    if r["extension"] == ".dta":
        for c in m.column_names:
            label = labels[c]
            matches = [topic for topic,rx in THEMES.items() if rx.search(c+" "+label)]
            if matches:
                themes[c] = "；".join(matches)
    # 分块控制宽表内存。缺失率采用每个文件前 1000 行；文本和键遍历全表。
    sample_n = min(m.number_rows,1000)
    variables = []
    if themes and sample_n:
        sample,_ = read(str(path),usecols=list(themes),row_limit=sample_n,**opts)
    else:
        sample = {}
    for c,theme in themes.items():
        n = len(sample.get(c,[]))
        miss = sum(map(blank,sample.get(c,[])))
        variables.append(dict(relative_path=r["relative_path"],charls=r["charls"],wave=r["wave"],module=r["module"],
                              variable=c,variable_label=labels[c],theme=theme,
                              rows_assessed=n,missing_n=miss,missing_rate=round(miss/n,8) if n else ""))
    source = key_source(r)
    ids = {c.lower():c for c in m.column_names if c.lower() in ("id","householdid","communityid")} if source else {}
    cols = sorted(set(strings) | set(ids.values()))
    masks = defaultdict(Counter)
    keys = Counter()
    prefix_bad = excluded = 0
    matched_columns = Counter()
    hits = cells = scanned = 0
    block = max(100,min(16000,500000//max(1,len(cols))))
    if cols:
        for offset in range(0,m.number_rows,block):
            data,_ = read(str(path),usecols=cols,row_offset=offset,row_limit=block,**opts)
            n = len(data[cols[0]])
            found = set()
            for c in strings:
                for idx,v in enumerate(data[c]):
                    if contains_case(v,raw_legacy):
                        matched_columns[c] += 1
                        found.add(idx)
                        cells += 1
            hits += len(found)
            scanned += n
            if source:
                for k,c in ids.items():
                    masks[k].update(map(mask,data[c]))
                for idx in range(n):
                    v = data[ids["id"]][idx] if "id" in ids else None
                    h = data[ids["householdid"]][idx] if "householdid" in ids else None
                    if not isinstance(v,str) or not re.fullmatch("[0-9]{11}" if r["wave"]=="2011" else "[0-9]{12}",v.strip()):
                        excluded += 1
                        continue
                    v = v.strip()
                    if isinstance(h,str) and h.strip() != v[:-2]:
                        prefix_bad += 1
                    if r["wave"] == "2011":
                        if not isinstance(h,str) or h.strip() != v[:-2]:
                            excluded += 1
                            continue
                        v = h.strip()+"0"+v[-2:]
                    keys[v] += 1
        if scanned != m.number_rows:
            raise ValueError("元数据与读取行数不符")
    if source:
        profiles[r["relative_path"]] = (masks,keys,excluded,prefix_bad)
        sources.setdefault((r["wave"],source),r["relative_path"])
    r.update(text_status="已全扫" if strings else "无字符列", text_rows_scanned=scanned if strings else 0,
             hit_rows=hits,hit_cells=cells,hit_columns="；".join(sorted(matched_columns)))
    dictionary.extend(variables)


def scan_records(records, headers):
    hits = cells = n = 0
    where = set()
    for row in records:
        n += 1
        found = False
        for i,v in enumerate(row):
            if isinstance(v,str) and CASE.search(v):
                found = True
                cells += 1
                where.add(headers[i] if i<len(headers) and headers[i] else f"列{i+1}")
        hits += found
    return n,hits,cells,where


def csv_no_match(path, head):
    # 全字节预筛可证明零命中；阳性文件再逐格解析。对保留引号的 CSV，
    # 搜索词不含引号/换行，CSV 转义不会切断词内字节。
    if path.stat().st_size < 2_000_000 or b"\0" in head or not shutil.which("rg"):
        return False
    patterns = [r"(?:^|[^a-z0-9])(?:uc|ibd)(?:$|[^a-z0-9])", "mesalazine", "colitis", "crohn"]
    for enc in ("utf8", "gb18030", "big5"):
        for term in ("结肠炎","溃结","克罗恩","炎症性肠病","美沙拉嗪","柳氮磺吡啶"):
            try:
                patterns.append("".join(r"\x"+format(b,"02x") for b in term.encode(enc)))
            except UnicodeEncodeError:
                continue
    cmd = ["rg","--no-config","--text","--quiet","--encoding","none","--no-unicode","-i","-e","|".join(patterns),"--",str(path)]
    return subprocess.run(cmd,stderr=subprocess.DEVNULL).returncode == 1


def alternate_workbook(r,path):
    with path.open("rb") as f:
        head=f.read(16384).lower()
    if b"<html" in head or b"<!doctype html" in head:
        with path.open("rb") as f:
            html=f.read()
        if not re.search(rb"<table\b",html,re.I):
            r.update(role="网页占位文件",text_status="非数据表",note="扩展名为 XLSX，内容为无表格的 HTML 响应页")
            return
    from python_calamine import CalamineWorkbook
    n=hits=cells=0
    where=set()
    with CalamineWorkbook.from_path(path) as wb:
        if not wb.sheet_names:
            raise ValueError("文件没有可读取的工作表")
        for name in wb.sheet_names:
            sheet=wb.get_sheet_by_name(name)
            records=iter(sheet.iter_rows())
            next(records,None)
            a,b,c,loc=scan_records(records,[])
            n+=a
            hits+=b
            cells+=c
            where.update(f"{name}/{k}" for k in loc)
    r.update(data_rows=n,text_rows_scanned=n,text_status="已全扫",hit_rows=hits,hit_cells=cells,
             hit_columns="；".join(sorted(where)),note="使用 Calamine 兼容工作簿格式")


def spreadsheet(r):
    path = ROOT/r["relative_path"]
    if r["extension"] == ".csv":
        csv.field_size_limit(sys.maxsize)
        with path.open("rb") as f:
            head = f.read(16384)
        if csv_no_match(path,head):
            r.update(text_status="已全扫",hit_rows=0,hit_cells=0,note="全文件字符词形字节预筛零命中；未统计总行数")
            return
        encs = ["utf-16"] if head.startswith((b"\xff\xfe",b"\xfe\xff")) else ["utf-8-sig","gb18030","big5","cp1252","latin1"]
        for enc in encs:
            try:
                with path.open(encoding=enc,newline="") as f:
                    first = f.read(16384)
                    f.seek(0)
                    try:
                        dialect = csv.Sniffer().sniff(first,delimiters=",;\t|")
                    except csv.Error:
                        dialect = csv.excel
                    reader = csv.reader(f,dialect)
                    headers = next(reader,[])
                    # 输出列序号，避免无表头文件的首行被当作字段标识而泄露数据。
                    stats = scan_records(reader,[])
                r["note"] = f"CSV {enc}，首行作表头"
                break
            except UnicodeError:
                if enc == encs[-1]:
                    raise
    else:
        from openpyxl import load_workbook
        try:
            wb = load_workbook(path,read_only=True,data_only=True)
        except Exception:
            return alternate_workbook(r,path)
        if not wb.worksheets:
            wb.close()
            return alternate_workbook(r,path)
        n=hits=cells=0
        where = set()
        try:
            for sheet in wb.worksheets:
                sheet.reset_dimensions()
                records = sheet.values
                next(records,None)
                a,b,c,locations = scan_records(records,[])
                n+=a
                hits+=b
                cells+=c
                where.update(f"{sheet.title}/{s}" for s in locations)
        except Exception:
            return alternate_workbook(r,path)
        finally:
            wb.close()
        stats = n,hits,cells,where
    n,hits,cells,where = stats
    r.update(data_rows=n,text_status="已全扫",text_rows_scanned=n,hit_rows=hits,hit_cells=cells,hit_columns="；".join(sorted(where)))


def safety():
    if not (ROOT/"CHARLS").is_dir() or PROJECT.name != "CHARLS_GI_Inflamm_Project":
        raise SystemExit("请核实外接卷挂载和脚本位置")
    for q in (PROJECT,OUT):
        if q.is_symlink() or not q.is_dir():
            raise SystemExit("输出目录不可用")
    for f in OUT.iterdir():
        if f.is_symlink() or (f.is_file() and f.stat().st_nlink>1):
            raise SystemExit("输出存在链接，停止写入")


def inventory_stage():
    rows = inventory()
    write_csv(OUT/"file_inventory.csv",FIELDS,rows)
    write_csv(OUT/"inventory_access_issues.csv",["relative_path","error"],(dict(relative_path=k,error=v) for k,v in errors))
    print(f"清点结束：{len(rows)} 个路径；{len(errors)} 项访问限制。",flush=True)
    return rows


if __name__ == "__main__" and sys.argv[1:]==["--inventory-only"]:
    safety()
    inventory_stage()
    sys.exit()

def review_charls_mentions(rows,dictionary):
    import pyreadstat as prs
    by_var={(v["relative_path"],v["variable"]):v for v in dictionary}
    people=defaultdict(set)
    per_wave=defaultdict(set)
    specific_sources=set()
    for r in rows:
        if r["charls"]!="是" or r["extension"]!=".dta" or not int(r["hit_rows"] or 0):
            continue
        path=ROOT/r["relative_path"]
        cols=r["hit_columns"].split("；")
        with path.open("rb") as f:
            marker=f.read(32)
        old=not marker.startswith(b"<") or b"<release>117" in marker
        opts=dict(encoding="ISO-8859-1" if old else None,output_format="dict",disable_datetime_conversion=True)
        _,m=prs.read_dta(path,metadataonly=True,**opts)
        use=list(dict.fromkeys(cols+[c for c in m.column_names if c in ("ID","householdID")]))
        terms=Counter()
        hit_rows=0
        sample=defaultdict(list)
        for offset in range(0,m.number_rows,8000):
            data,_=prs.read_dta(path,usecols=use,row_offset=offset,row_limit=8000,**opts)
            for idx in range(len(data[cols[0]])):
                rowterms=set()
                for c in cols:
                    v=data[c][idx]
                    if offset+idx<1000:
                        sample[c].append(v)
                    if not v:
                        continue
                    txt=legacy_text(v) if old else v
                    matched={x.lower() for x in CASE.findall(txt)}
                    if "溃疡性结肠炎" in matched:
                        specific_sources.add(f"{r['wave']} 年 {path.stem} 的 {c}")
                    terms.update(matched)
                    rowterms.update(matched)
                if not rowterms:
                    continue
                hit_rows+=1
                if "ID" not in data:
                    continue
                key=data["ID"][idx].strip()
                if r["wave"]=="2011":
                    if not re.fullmatch("[0-9]{11}",key) or data["householdID"][idx].strip()!=key[:-2]:
                        continue
                    key=key[:-2]+"0"+key[-2:]
                if re.fullmatch("[0-9]{12}",key):
                    per_wave[r["wave"]].add(key)
                    for term in rowterms:
                        people[term].add(key)
        if hit_rows!=int(r["hit_rows"]):
            raise ValueError("CHARLS 命中行的独立解码复核不一致："+r["relative_path"])
        r["note"]+="；匹配词（单元格数）："+"、".join(f"{k} × {v}" for k,v in sorted(terms.items()))
        for c in cols:
            k=(r["relative_path"],c)
            if k in by_var:
                if "开放文本实测命中" not in by_var[k]["theme"]:
                    by_var[k]["theme"]+="；开放文本实测命中"
                continue
            vals=sample[c]
            miss=sum(map(blank,vals))
            label=m.column_names_to_labels[c] or ""
            var=dict(relative_path=r["relative_path"],charls="是",wave=r["wave"],module=r["module"],variable=c,
                     variable_label=legacy_text(label) if old else label,theme="开放文本实测命中",
                     rows_assessed=len(vals),missing_n=miss,missing_rate=round(miss/len(vals),8) if vals else "")
            dictionary.append(var)
            by_var[k]=var
    return len(set().union(*people.values())),{k:len(v) for k,v in people.items()},{k:len(v) for k,v in per_wave.items()},sorted(specific_sources)


def report(rows,dictionary,mentions):
    real = [r for r in rows if r["role"] not in ("系统伴随文件","非普通文件（未跟随）","无法访问")]
    ch = [r for r in real if r["charls"]=="是"]
    tables = [r for r in real if r["extension"] in (".dta",".sav",".csv",".xlsx")]
    webpages = [r for r in tables if r["role"]=="网页占位文件"]
    tables = [r for r in tables if r["role"]!="网页占位文件"]
    cases = [r for r in ch if r["role"]=="数据表" and r["extension"] in (".dta",".sav",".csv",".xlsx")]
    errors_read = [r for r in tables if r["text_status"]=="读取失败"]
    lines = []
    put = lines.append
    def md(head, body):
        put("| "+" | ".join(head)+" |")
        put("|"+"|".join("---" for _ in head)+"|")
        for row in body:
            put("| "+" | ".join(str(x).replace("|","\\|").replace("\n"," ") for x in row)+" |")
        put("")
    def verified(r):
        return r["metadata_status"]=="成功" and r["extension"]==".dta"
    def badge(d,a):
        return "可读取" if d else "仅见包名，包内未核实" if a else "未发现数据文件"
    put("# CHARLS 消化道与炎症研究数据审计")
    put("")
    put(f"扫描卷：`{ROOT}`。按路径计数，保留各目录中的副本。递归清点排除了本工程，未跟随符号链接，未读取 ZIP/RAR 成员或解压数据包。")
    put("")
    put("## 一、文件覆盖与波次")
    put("")
    counts = Counter(r["extension"] for r in real)
    md(["扩展名"]+sorted(EXT),[["普通数据／文档路径数"]+[counts[e] for e in sorted(EXT)]])
    put(f"清单共 {len(rows):,} 行，其中 {sum(r['role']=='系统伴随文件' for r in rows):,} 个 `._` 系统伴随文件只登记路径和大小。另有 {sum(r['role']=='非普通文件（未跟随）' for r in rows):,} 个非普通文件路径未跟随。遍历或取文件属性时有 {len(errors)} 项访问限制，详见 `inventory_access_issues.csv`。")
    put("")
    if errors:
        put("受限位置"+("（前六项）" if len(errors)>6 else "")+"："+"、".join(f"`{k}`" for k,v in errors[:6])+"。")
        put("")
    body=[]
    for w in WAVES:
        sub=[r for r in ch if r["wave"]==w and r["module"]=="主问卷波次"]
        d=[r for r in sub if verified(r)]
        a=[r for r in sub if r["extension"] in ARCH and not re.search("code.?book|documentation|questionnaire.*pdf",Path(r["relative_path"]).name,re.I)]
        body.append([w,len(d),len(a),badge(d,a)])
    md(["主问卷波次","可读 DTA 文件","相关压缩包路径¹","核实状态"],body)
    body=[]
    for label,tag,w in (("2011 血检","血检","2011"),("2015 血检","血检","2015"),("2014 生命历程","生命历程","2014"),("死亡／退访","死亡／退访",None),("Harmonized CHARLS","Harmonized CHARLS",None)):
        sub=[r for r in ch if tag in r["module"] and (not w or r["wave"]==w)]
        d=[r for r in sub if verified(r)]
        a=[r for r in sub if r["extension"] in ARCH and "do_file" not in r["relative_path"].lower()]
        ex="、".join(sorted({Path(r["relative_path"]).name for r in d or a})[:4])
        body.append([label,len(d),len(a),badge(d,a),ex or "—"])
    md(["专题模块","可读 DTA","相关压缩包¹","核实状态","文件示例"],body)
    blood=[(w,"血检") in sources for w in ("2011","2015")]
    put("双期血检："+("两期均有可读取的个体记录。" if all(blood) else "当前可直接读取的血检文件不足两期，无法实测双期血检交集。"))
    put("")
    put(f"¹ 全盘登记 {sum(r['extension'] in ARCH for r in real):,} 个 ZIP/RAR。包名和字节数见文件清单；同一资料可有多个包或同时有散装文件。普通 Biomarker 体测模块单列在所属波次，血液生化指标以 Blood 文件为依据。")
    put("")
    put("## 二、变量字典与开放文本")
    put("")
    dt=[r for r in real if r["extension"]==".dta"]
    put(f"全盘 {len(dt):,} 个 DTA 中，{sum(verified(r) for r in dt):,} 个成功读取元数据。按变量名、标签及开放文本实测命中共收录 {len(dictionary):,} 条文件－变量记录，其中 CHARLS {sum(v['charls']=='是' for v in dictionary):,} 条。缺失率按各文件前至多 1,000 行计算，分母和缺失数逐变量导出。系统缺失、空串和纯空白记为缺失；未重编码有数值的拒答、不知道或跳题代码。此顺序样本可能受原始排序影响。")
    put("")
    md(["CHARLS 变量主题","命中的文件－变量数"],[(topic,sum(v["charls"]=="是" and topic in v["theme"] for v in dictionary)) for topic in [*THEMES,"开放文本实测命中"]])
    put("大 CSV 先对整文件做词形字节检索；可排除全部词形时直接记零，此时总行数留空。其余表按记录解析。文本扫描覆盖 DTA/SAV 的原始字符串列和 CSV/XLSX 数据区。同行多列命中计一条，同一单元格多次命中计一格。UC、IBD 要求两侧没有英文字母或数字，忽略大小写。文件名、变量标签、数值标签及 PDF/TXT 文档均未用作受访者文本。")
    put("")
    def metrics(group):
        finished = [r for r in group if r["hit_rows"]!=""]
        return [len(group),len(finished),sum(int(r["hit_rows"])>0 for r in finished),sum(int(r["hit_rows"]) for r in finished),sum(int(r["hit_cells"]) for r in finished)]
    md(["文本来源","应查文件","完成","有命中文件","命中记录行","命中单元格"],[
        ["CHARLS 数据表",*metrics(cases)],["CHARLS 索引／清单",*metrics([r for r in tables if r["charls"]=="是" and r["role"]=="索引／清单"])],
        ["其他项目数据表与索引",*metrics([r for r in tables if r["charls"]=="否" and r["role"]!="IDL 科学数组"])],
        ["其他项目 IDL 数组（行指顶层对象）",*metrics([r for r in tables if r["role"]=="IDL 科学数组"])],
    ])
    hit_cases = [r for r in cases if r["hit_rows"] and int(r["hit_rows"])>0]
    if hit_cases:
        md(["CHARLS 命中文件（卷内相对路径）","命中行","列"],[(r["relative_path"],r["hit_rows"],r["hit_columns"]) for r in hit_cases])
        total,terms,waves,specific_sources=mentions
        put("按统一个人 ID 跨文件、跨波次去重，共 "+str(total)+" 人有文本命中（"+"，".join(f"{w} 年 {n} 人" for w,n in sorted(waves.items()))+"）。")
        put("")
        md(["原文命中词","涉及的唯一个人"],sorted(terms.items()))
        if specific_sources:
            put("、".join(specific_sources)+" 明确出现“溃疡性结肠炎”，可直接标记为文本报告的 UC 候选。")
        put("仅写“结肠炎”的受访者无法据此判定 UC/IBD。以上人数反映可见原文；无临床确证，也不能据此估算患病率。")
        put("")
        put("旧版 Stata 中文逐单元格恢复编码，以上命中词均用 GB18030 复核。逐文件行数包含目录副本；同人跨列、跨模块也可能重复。")
    else:
        put("在已完成扫描的 CHARLS 数据表中，开放文本命中 0 条，无法据此直接识别 UC/IBD。消化系统疾病问项可用于描述较宽的症状或疾病类别，无法替代 UC 诊断。")
    put("")
    put(f"逐文件命中行数、单元格数、列名或列序号及扫描状态见 `file_inventory.csv`。发现 {len(webpages)} 个 XLSX 扩展名对应无表格的网页占位文件。另有 {len(errors_read)} 个文件读取失败，两类均留空。归档内的记录及未能访问的位置均不计为零。")
    put("")
    put("## 三、ID 格式与实测链接")
    put("")
    labels = {"id":"个人 ID","householdid":"家庭 ID","communityid":"社区 ID"}
    def show(counter):
        return "、".join(f"{m} × {n:,}" for m,n in sorted(counter.items())) or "字段缺失"
    body=[]
    for (wave,kind),path in sorted(sources.items()):
        masks,keys,excluded,prefix_bad=profiles[path]
        body.append([wave+" "+kind,*[show(masks[k]) for k in labels],len(keys),sum(keys.values())-len(keys),excluded,prefix_bad])
    md(["来源","个人 ID","家庭 ID","社区 ID","有效唯一个人","重复行","排除行","家庭前缀不符行"],body)
    put("主文件使用 Demographic_Background，另核对 Health_Status_and_Functioning 与 Blood。抽取所列文件的全部 ID，保留字符串前导零。依据盘内 `CHARLS/05_2013_Wave2/Documentation/CHARLS_Wave2_Release_Note.pdf` 第 3 页，2011 基线采用“9 位家庭号 + 0 + 个人号末两位”；先验证家庭号等于个人号前 9 位。后续各波保留 12 位个人号。所有交集均按唯一有效个人键计数。")
    put("")
    def keyset(w,k):
        p=sources.get((w,k))
        return set(profiles[p][1]) if p else None
    def rate(n,d):
        return f"{100*n/d:.2f}%" if d else "—"
    def compare(label,sets):
        if any(s is None for s in sets):
            return [label,"—","—","未实测","—","—"]
        n=len(set.intersection(*sets))
        return [label,len(sets[0]),len(sets[-1]),n,rate(n,len(sets[0])),rate(n,len(sets[-1]))]
    comparisons=[]
    for a,b in itertools.combinations(WAVES,2):
        aa,bb=keyset(a,"人口学"),keyset(b,"人口学")
        if aa is not None and bb is not None or a=="2011":
            comparisons.append(compare(f"{a} → {b} 人口学",[aa,bb]))
    available=[w for w in WAVES if keyset(w,"人口学") is not None]
    if len(available)>2:
        comparisons.append(compare(" ∩ ".join(available)+" 人口学",[keyset(w,"人口学") for w in available]))
    for w in WAVES:
        if keyset(w,"血检") is not None:
            comparisons.append(compare(w+" 血检 → 同波人口学",[keyset(w,"血检"),keyset(w,"人口学")]))
    if keyset("2015","血检") is not None:
        comparisons.append(compare("2011 人口学 → 2015 血检",[keyset("2011","人口学"),keyset("2015","血检")]))
    comparisons.append(compare("2011 → 2015 血检",[keyset("2011","血检"),keyset("2015","血检")]))
    md(["链接的样本","首端人数","末端人数","共同人数","占首端","占末端"],comparisons)
    put("当多个目录含同波同模块时，取相对路径排序首个成功读取的文件；匹配未叠加目录副本。")
    put("")
    md(["人口学匹配来源","卷内路径"],[(w,p) for (w,k),p in sorted(sources.items()) if k=="人口学"])
    put("这些比例以具体模块的人数为分母，受各波入样、访谈和模块覆盖影响。仅见压缩包的波次无法计算实际匹配率。")
    put("")
    return "\n".join(lines)


def run():
    safety()
    repair = sys.argv[1:]==["--retry-failed"]
    if repair or sys.argv[1:]==["--use-inventory"]:
        with (OUT/"file_inventory.csv").open(encoding="utf-8-sig",newline="") as f:
            rows=list(csv.DictReader(f))
        with (OUT/"inventory_access_issues.csv").open(encoding="utf-8-sig",newline="") as f:
            errors.extend((r["relative_path"],r["error"]) for r in csv.DictReader(f))
    elif sys.argv[1:]:
        raise SystemExit("用法：无参数完整运行，或 --inventory-only 后 --use-inventory")
    else:
        rows=inventory_stage()
    dictionary=[]
    if repair:
        redo = {r["relative_path"] for r in rows if key_source(r) or r["text_status"]=="读取失败" or (r["extension"]==".xlsx" and r["data_rows"]=="0")}
        with (OUT/"relevant_variables_dictionary.csv").open(encoding="utf-8-sig",newline="") as f:
            dictionary.extend(v for v in csv.DictReader(f) if v["relative_path"] not in redo)
    ordered=sorted(rows,key=lambda r:(r["charls"]!="是",r["extension"]!=".dta",r["relative_path"]))
    count=0
    for r in ordered:
        if repair and r["relative_path"] not in redo:
            continue
        if r["role"] not in ("数据表","索引／清单","IDL 科学数组"):
            continue
        for field in FIELDS[7:]:
            r[field]=""
        try:
            if r["extension"] in (".dta",".sav"):
                stata_spss(r,dictionary)
            else:
                spreadsheet(r)
        except Exception as e:
            r.update(text_status="读取失败",hit_rows="",hit_cells="",hit_columns="",note=type(e).__name__+": "+str(e)[:200])
            if not r["metadata_status"] and r["extension"] in (".dta",".sav"):
                r["metadata_status"]="失败"
        count+=1
        if count==1 or count%500==0:
            print(f"已处理 {count:,} 个表文件",flush=True)
    for r in rows:
        r["note"]=r["note"].split("；匹配词（单元格数）：")[0]
    mentions=review_charls_mentions(rows,dictionary)
    write_csv(OUT/"file_inventory.csv",FIELDS,rows)
    write_csv(OUT/"relevant_variables_dictionary.csv",DICT,dictionary)
    (OUT/"01_audit_report.md").write_text(report(rows,dictionary,mentions),encoding="utf-8")
    print((OUT/"01_audit_report.md").read_text(encoding="utf-8"),flush=True)


if __name__=="__main__":
    run()
