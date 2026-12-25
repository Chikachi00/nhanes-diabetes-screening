"""Exploratory NHANES stability checks. Requires Python, numpy, pandas. No participant-level exports."""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'): os.environ[k]='1'
import numpy as np, pandas as pd, sys, io, time, json
from pathlib import Path
from zipfile import ZipFile
from concurrent.futures import ProcessPoolExecutor
out=Path(__file__).resolve().parent
src=out.parents[1]/'reproducibility'
def read(n,k):
 return pd.read_csv(src/(k+'.csv'))
raw=read(6,'main_inputs/full_base').set_index('SEQN')
dev=read(6,'main_archive/development_oof')
ev=read(6,'main_archive/evaluation_predictions')
d=raw.loc[pd.concat([dev.SEQN,ev.SEQN])]
assert d.index.is_unique and len(d)==24629 and d.scope.eq(1).all()
cycles='EFGHIJ'
c=d.cycle.to_numpy()
base=d.wt.to_numpy()
ages=d.age.to_numpy()
old=ages>=60
high=(d.ins*d.usual).to_numpy()==1
y=(d.hba1c.to_numpy()>=6.5).astype(float)
assert (sum(y[:12781]),sum(y[12781:]))==(436,356)
psu=d.cycle+'/'+d.strata.astype(str)+'/'+d.psu.astype(str)
mult=read(4,'main_inputs/replicate_multipliers').set_index('PSU_key')
idx=mult.index.get_indexer(psu)
assert min(idx)>=0 and mult.shape==(184,1000)
M=mult.to_numpy()
a=ages/10-5
w=10*(d.waist.to_numpy()/d.height.to_numpy()-.55)
def rcs(t):
 f=lambda u:np.maximum(t-u,0)**3
 return (f(2.5)-f(4.6)*4.8/2.7+f(7.3)*2.1/2.7)/4.8**2
X=np.column_stack((np.ones(len(d)),a,w,d.male,d.famhx,d.htn,d.inactive,rcs(a+5)-rcs(5),a*w))
assert np.isfinite(X).all() and np.isfinite(d[['usual','ins','bmi','hba1c']]).all().all()
wa=d.waist.to_numpy()/2.54
bp=np.where(d.male==1,np.digitize(wa,[37,40,50]),np.digitize(wa,[31.5,35,49]))
bang=np.digitize(ages,[40,50,60])+np.maximum(bp,np.digitize(d.bmi,[25,30,40]))+X[:,3:7].sum(1)-1
b=bang>=5
models={7:'linear',8:'spline',9:'spline_interaction'}
def prob(x):return 1/(1+np.exp(-x))
def fit(x,t,v):
 # L2 on standardised slopes is equivalent to a variance-weighted diagonal penalty on raw slopes.
 v=v*(len(v)/v.sum())
 mu=v@x/len(v)
 pen=(v@(x*x))/len(v)-mu*mu
 pen[0]=0
 beta=np.zeros(x.shape[1]);beta[0]=-4.
 for it in range(35):
  pr=prob(x@beta)
  grad=(v*(pr-t))@x+pen*beta
  if np.max(abs(grad))<1e-7:return beta
  h=x.T@(x*(v*pr*(1-pr))[:,None])+np.diag(pen)
  delta=np.linalg.solve(h,grad)
  beta-=delta/max(1,np.max(abs(delta))/3)
 raise ValueError('fit did not converge')
def auc(score,t,v):
 order=np.argsort(score)
 s=score[order];u=v[order];yy=t[order]
 g=np.r_[0,np.flatnonzero(np.diff(s))+1]
 pos=np.add.reduceat(u*yy,g);neg=np.add.reduceat(u*(1-yy),g)
 return pos@(np.cumsum(neg)-neg*.5)/(pos.sum()*neg.sum())
def cut(p,v,target,sens=False):
 o=np.argsort(-p);en=np.r_[np.flatnonzero(np.diff(p[o])),len(o)-1]
 mass=np.cumsum(v[o])[en]/v.sum()
 j=np.flatnonzero(mass>=target-1e-12)[0] if sens else np.argmin(abs(mass-target))
 return p[o[en[j]]]
groups=dict(young=ages<40,mid=(ages>=40)&~old,old=old,high=high,low=~high)
def measure(ix,v,s,f,eq):
 t=y[ix];wt=v[ix];u=wt*t;found=u*f
 def sens(mask):
  m=mask[ix];return found[m].sum()/u[m].sum() if u[m].sum()>0 else np.nan
 z=dict(sensitivity=100*found.sum()/u.sum(),referral=100*(wt@f)/wt.sum(),found_per1000=1000*found.sum()/wt.sum(),
 missed_per1000=1000*(u.sum()-found.sum())/wt.sum(),auc=auc(s,t,wt),oe=u.sum()/(wt@s) if eq else np.nan)
 for key,m in groups.items():z[key]=100*sens(m)
 z['gap']=z['high']-z['low']
 return z
def calc(rep):
 v=base if rep<0 else base*M[idx,rep]
 cache={};rows={};decisions=[];foldrows=[];checks={}
 masks={s:np.flatnonzero(c==s) for s in cycles}
 def ids(s):return np.concatenate([masks[j] for j in s])
 def train(s,k):
  if (s,k) not in cache:
   i=ids(s);cache[s,k]=fit(X[i,:k],y[i],v[i])
  return cache[s,k]
 def test(tr,te,scenario):
  assert not set(tr)&set(te)
  i=ids(tr);j=ids(te);wt=v[i];pos=(wt>0);op=pos&old[i]&(y[i]==1)
  tar=wt@b[i]/wt.sum();ts=wt[op]@b[i][op]/wt[op].sum()
  ls={};oo={}
  for k in (models if scenario=='nested' else [7]):
   logits=np.concatenate([X[masks[g],:k]@train(tr.replace(g,''),k) for g in tr])
   ls[k]=wt@(np.logaddexp(0,logits)-y[i]*logits)/wt.sum()
   oo[k]=prob(logits)
  sel=min(ls,key=ls.get)
  preds={'Bang':(bang[j],b[j])}
  for k in sorted({7,sel}):
   p=oo[k];lo=cut(p[pos],wt[pos],tar);hi=min(lo,cut(p[op],wt[op],ts,True))
   coef=train(tr,k);pr=prob(X[j,:k]@coef)
   f0=pr>=lo;f1=pr>=np.where(old[j],hi,lo);f4=f0|old[j]
   assert (f1>=f0).all() and (f4>=f1).all()
   names=(['fixed'] if k==7 else [])+(['selected'] if k==sel and scenario=='nested' else [])
   for name in names:
    for label,flag in zip(['R0','R1','R4'],[f0,f1,f4]):preds[name+'_'+label]=(pr,flag)
   if rep<0:
    decisions.append(dict(analysis=scenario,train=tr,test=te,model=models[k],selected=k==sel,threshold_R0=lo,threshold_old_R1=hi,
      **{'loss_'+models[h]:l for h,l in ls.items()},**{'coef_'+h:val for h,val in zip('intercept a w male famhx htn inactive spline interaction'.split(),coef)}))
    if scenario=='forward':
     checks.update(prob_max_error=float(abs(pr-ev.probability.to_numpy()).max()),oof_max_error=float(abs(p-prob(dev.lp_oof.to_numpy())).max()))
     for h,flag in zip(['Bang','S0','S1','S4'],[b[j],f0,f1,f4]):checks[h]=int(sum(flag!=ev[h].to_numpy()))
     assert max(checks.values())<1e-4,checks
  if rep<0 and scenario=='nested':
   for name,(s,f) in preds.items():foldrows.append(dict(test=te,n=len(j),positive=int(y[j].sum()),rule=name,**measure(j,v,s,f,name!='Bang')))
  return j,preds,models[sel]
 def score(label,ix,pr):
  for name,(s,f) in pr.items():rows[label,name]=measure(ix,v,s,f,name!='Bang')
 for tr,te,label in [('EFG','HIJ','forward'),('HIJ','EFG','reverse')]:
  ix,pr,_=test(tr,te,label);score(label,ix,pr)
 folds=[test(cycles.replace(g,''),g,'nested') for g in cycles]
 assert np.array_equal(np.concatenate([x[0] for x in folds]),np.arange(len(y)))
 score('nested',np.arange(len(y)),{name:tuple(np.concatenate([x[1][name][j] for x in folds]) for j in (0,1)) for name in folds[0][1]})
 return rows,decisions,foldrows,checks,[x[2] for x in folds]
if __name__=='__main__':
 start=time.time()
 point,decisions,folds,checks,choices=calc(-1)
 def save(data,name):pd.DataFrame(data).to_csv(out/(name+'.csv'),index=False)
 table=[dict(analysis=g,rule=r,**m) for (g,r),m in point.items()]
 print(checks,choices,round(time.time()-start,2),flush=True)
 print(pd.DataFrame(table).round(3).to_string(index=False),flush=True)
 save(table,'estimates');save(decisions,'fit_details');save(folds,'by_cycle')
 (out/'checks.json').write_text(json.dumps(checks,indent=2))
 N=int(sys.argv[1]) if len(sys.argv)>1 else 0
 assert 0<=N<=1000
 if N:
  with ProcessPoolExecutor(max_workers=6) as pool:
   res=[]
   for r in pool.map(calc,range(N),chunksize=2):
    res.append(r)
    if len(res)%50==0:print(len(res),round(time.time()-start,1),flush=True)
  records=[];intervals=[]
  for n,(m,_,_,_,ch) in enumerate(res):
   for (g,r),x in m.items():records.append(dict(rep=n+1,analysis=g,rule=r,**x))
  save(records,'replicates')
  save([dict(rep=n+1,**dict(zip(cycles,x[4]))) for n,x in enumerate(res)],'choices')
  for (g,r),x in point.items():
   refs=['absolute']+(['Bang'] if r!='Bang' else [])+([r[:-1]+'0'] if r.endswith('R1') else [])
   if r.startswith('selected'):refs.append(r.replace('selected','fixed'))
   for ref in refs:
    for metric,val in x.items():
     if not np.isfinite(val) or (ref=='Bang' and metric=='oe'):continue
     def get(m):return m[g,r][metric]-(0 if ref=='absolute' else m[g,ref][metric])
     arr=np.array([get(t[0]) for t in res]);l,h=np.nanpercentile(arr,[2.5,97.5])
     intervals.append(dict(analysis=g,rule=r,reference=ref,metric=metric,estimate=get(point),lo=l,hi=h,valid=np.isfinite(arr).sum()))
  save(intervals,'intervals')
