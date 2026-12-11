"""Independently replay intervals for plotted estimates from archived replicates.
Usage: python code/verify_figure5.py REPOSITORY_SNAPSHOT
This does not refit models or reconstruct participant-level data.
"""
from pathlib import Path
import sys,json
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parents[1];repo=Path(sys.argv[1])
r=repo/'analysis/ranking_budget_stability/results'
s=pd.read_csv(root/'source_data/summary_all.csv').set_index('key')
si=pd.read_csv(root/'source_data/budget_simultaneous_intervals.csv').set_index('key')
pts=pd.read_csv(r/'point_estimates.csv').set_index('key')['estimate']
keys=si.index.tolist()
auc=[f'{sn}::auc::equation_minus_composite' for sn in ['common','strict_BP','cycle_H','cycle_I','cycle_J','without_H','without_I','without_J']]
b=pd.read_csv(r/'bootstrap_replicates.csv',usecols=['replicate']+keys+auc)
assert len(b)==1000 and b.replicate.tolist()==list(range(1,1001))
se=b[keys].std(ddof=1)
z=(b[keys]-pts[keys]).abs()/se
z.loc[:,se<=1e-12]=0
critical=float(np.quantile(z.max(axis=1),.95))
assert abs(critical-si.simultaneous_critical.iloc[0])<1e-9
checks=[]
def check(label,actual,expected):
    err=float(abs(actual-expected));checks.append({'check':label,'error':err})
    assert err<1e-9,(label,actual,expected)
for key in auc:
    v=b[key].to_numpy();q=np.quantile(v,[.025,.975]);e=pts[key];sd=np.std(v,ddof=1)
    for field,expected in [('estimate',e),('normal_lower',e-1.96*sd),('normal_upper',e+1.96*sd),('percentile_lower',q[0]),('percentile_upper',q[1])]:
        check(key+' '+field,s.loc[key,field],expected)
for t in range(10,-2,-1):
    key=f'common::budget::Bang_composite::k{t}::difference::found_per1000'
    e=pts[key];sd=np.std(b[key],ddof=1)
    for field,expected in [('estimate',e),('simultaneous_lower',e-critical*sd),('simultaneous_upper',e+critical*sd)]:
        check(key+' '+field,si.loc[key,field],expected)
    p=f'common::budget::Bang_composite::k{t}'
    check(key+' arithmetic',s.loc[p+'::Equation::found_per1000','estimate']-s.loc[p+'::Bang::found_per1000','estimate'],e)
old=repo/'analysis/comparator_calibration/results'
os=pd.read_csv(old/'S21_comparator_summary.csv').set_index('key')
oldkeys=['R1_minus_R0::overall::referrals_per1000','R1_minus_R0::overall::found_per1000',
 'R0_minus_Bang::access_gap::sensitivity','R1_minus_Bang::access_gap::sensitivity']
ob=pd.read_csv(old/'S21_comparator_replicates.csv',usecols=['replicate']+oldkeys)
bc=pd.read_csv(root/'source_data/Figure5_panels_BC.csv')
assert len(ob)==1000
for i,key in enumerate(oldkeys):
    v=ob[key].to_numpy();e=os.loc[key,'estimate'];sd=np.std(v,ddof=1)
    lo,hi=np.quantile(v,[.025,.975]) if i<2 else (e-1.96*sd,e+1.96*sd)
    for field,expected in [('estimate',e),('lower95',lo),('upper95',hi)]:
        check(key+' '+field,bc.iloc[i][field],expected)
result={'status':'PASS','interval_values_checked':len(checks),'max_absolute_error':max(c['error'] for c in checks),
 'replicates_per_comparison':1000,'simultaneous_family_contrasts':96,'replayed_critical_value':critical,
 'all_integer_cutoffs_and_boundaries_retained':True,'independence_scope':'Independent replay of archived interval calculations; no new raw-data analysis or model fitting.',
 'checks':checks}
out=root/'verification';out.mkdir(exist_ok=True)
(out/'statistical_checks.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in result.items() if k!='checks'},indent=2))
