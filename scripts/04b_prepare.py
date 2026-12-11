"""Regenerate participant inputs from the current cohort. Reuse verified CCA aggregates."""
from pathlib import Path
import hashlib, importlib, json, os, shutil, subprocess, sys
import pandas as pd
root=Path(__file__).resolve().parents[1]
work=Path(sys.argv[1])
runtime=(root/'.runtime')
assert runtime.is_dir() and (root/'raw_staged').is_dir()
assert work.parent.resolve()==runtime.resolve() and not any(work.iterdir())
tables=root/'results/tables'
lock=json.loads((runtime/'pre_upgrade_hashes.json').read_text())
def read(name):
    f=tables/('04_'+name+'.csv')
    assert hashlib.sha256(f.read_bytes()).hexdigest()==lock['csv_manifest'][f.name]['sha256']
    return pd.read_csv(f,low_memory=False,float_precision='round_trip')
prev=work/'previous_results/tables';prev.mkdir(parents=True)
diag=read('mi_diagnostics')
if 'previous_30_Rhat' in diag:
    diag['classical_Rhat']=diag.previous_30_Rhat
diag.to_csv(prev/'04_mi_diagnostics.csv',index=False)
subprocess.run([sys.executable,'-B',str(root/'scripts/03_model_io.py'),str(work)],check=True)
subprocess.run([os.environ.get("CHARLS_RAW_PYTHON",sys.executable),'-B',str(root/'scripts/04_raw_checks.py'),str(work)],check=True)
for a,b in {'flow':'flow','missingness':'missingness','missing_groups':'missing_groups','component_contrasts':'component_contrasts','FI_incidence':'fi_incident','FI_mixed_slopes':'fi_slopes','W6_prevalence':'wave_summ','W6_OR':'wave_coeff','W6_OOF_AUC':'wave_au','W6_symptom_OR':'wave_cross','W6_purification':'wave_pure','W6_pure_blood':'wave_lab'}.items():
    read(a)
    shutil.copyfile(tables/('04_'+a+'.csv'),work/(b+'.csv'))
for a,b in [('sensitivity_HR','scenario'),('scenario_coefficients','coef04'),('forest_subgroups','forest')]:
    x=read(a)
    if b=='forest':x=x.drop(columns='interaction_BH_q')
    for k,z in x.groupby('outcome'):z.to_csv(work/(b+'_'+k+'.csv'),index=False)

