"""Launch the published analysis in a separate, private working tree."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

REPO = Path(__file__).resolve().parents[1]
STEPS = {
    'inventory': ['01_audit_charls_inventory.py','01b_stage_archives_and_feasibility.py'],
    'cohort': ['02a_audit_qu011_and_harmonized_diff.py','02b_build_master_cohort.py'],
    'primary': ['03_primary_modeling.R'],
    'sensitivity': ['04_sensitivity_and_robustness.R'],
    'upgrade': ['04b_logical_coherence_upgrades.R'],
    'tables': ['05a_generate_publication_figures.py','05b_export_manuscript_tables_and_lock.py'],
    'nhanes': ['06c_nhanes_instrument_benchmark.R'],
    'figures': ['07_publication_figures.py'],
}

def verify():
    from openpyxl import load_workbook
    for line in (REPO/'SHA256_MANIFEST.txt').read_text().splitlines():
        digest,name=line.split('  ',1)
        if hashlib.sha256((REPO/name).read_bytes()).hexdigest()!=digest:raise ValueError(name)
    data=REPO/'extended_data'
    lock=json.loads((data/'manuscript_numbers_lock.json').read_text())
    wb=load_workbook(data/'04_sensitivity_audit.xlsx',read_only=True,data_only=True)
    rows=iter(wb['mi_vs_CCA'].values);columns=next(rows);seen=set()
    for row in rows:
        v=dict(zip(columns,row))
        key='/'.join(v[x] for x in ['model','term','outcome','method'])
        if key in lock['headline']:
            for field,true in lock['headline'][key].items():
                if abs(true-v[field])>1e-10*max(1,abs(true)):raise ValueError((key,field))
            seen.add(key)
    wb.close()
    if seen!=set(lock['headline']):raise ValueError('Missing primary contrasts')
    print(f'Aggregate checks passed: {len(seen)} locked contrasts and the complete file manifest.')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',choices=['verify','all',*STEPS])
    p.add_argument('--config',type=Path,default=REPO/'config.yaml')
    a=p.parse_args()
    if a.stage=='verify':verify();return
    import yaml
    cfg=yaml.safe_load(a.config.read_text())
    def resolve(key):
        value=Path(cfg[key]).expanduser()
        return (a.config.parent/value).resolve()
    root=resolve('private_project');native=resolve('nhanes_archive')
    if root.name!='CHARLS_GI_Inflamm_Project' or root.is_relative_to(REPO) or root in REPO.parents:
        raise ValueError('Choose a separate private project named CHARLS_GI_Inflamm_Project.')
    if not (root.parent/'CHARLS').is_dir():raise FileNotFoundError('Expected licensed CHARLS source tree beside the private project.')
    marker=root/'.charls_reproduction'
    if root.exists() and any(root.iterdir()) and not marker.is_file():
        raise FileExistsError('Use a new private directory to avoid overwriting an existing analysis.')
    root.mkdir(exist_ok=True,parents=True);marker.touch()
    for part in ['scripts','audit','data_derived','raw_staged','results/tables','results/figures','.runtime']:
        (root/part).mkdir(exist_ok=True,parents=True)
    for f in (REPO/'scripts').iterdir():
        if f.suffix in ['.R','.py'] and f.name!='run_analysis.py':shutil.copyfile(f,root/'scripts'/f.name)
    env=dict(os.environ,CHARLS_MODEL_PYTHON=sys.executable,CHARLS_RAW_PYTHON=str(cfg.get('raw_python') or sys.executable),
             NHANES_ARCHIVE=str(native),CHARLS_WORKERS=str(cfg.get('workers',4)),PYTHONDONTWRITEBYTECODE='1')
    for stage in (STEPS if a.stage=='all' else [a.stage]):
        for file in STEPS[stage]:
            raw=stage in ['inventory','cohort']
            exe='Rscript' if file.endswith('.R') else env['CHARLS_RAW_PYTHON'] if raw else sys.executable
            subprocess.run([exe,str(root/'scripts'/file)],cwd=root,env=env,check=True)
        if stage=='sensitivity':
            files=sorted((root/'results/tables').glob('04_*.csv'))
            checkpoint={'csv_manifest':{f.name:{'sha256':hashlib.sha256(f.read_bytes()).hexdigest()} for f in files}}
            (root/'.runtime/pre_upgrade_hashes.json').write_text(json.dumps(checkpoint))

if __name__=='__main__':main()
