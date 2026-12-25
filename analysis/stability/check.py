"""Separate point-fit implementation and interval replay. Run after analysis.py 1000."""
import numpy as np,pandas as pd
from pathlib import Path
from statistics import quantiles
here=Path(__file__).resolve().parent
data=here.parents[1]/'reproducibility'
read=lambda name:pd.read_csv(here/(name+'.csv'))
d=pd.read_csv(data/'main_inputs/full_base.csv').query('scope==1').dropna(subset='age male waist height bmi famhx htn inactive hba1c ins usual'.split()).sort_values('SEQN')
assert len(d)==24629
age=d.age.values; y=(d.hba1c.values>=6.5); wt=d.wt.values; cy=d.cycle.values
def points(v,bins):return sum((v>=cut).astype(int) for cut in bins)
bw=d.waist.values/2.54
bang=points(age,[40,50,60])+np.maximum(points(d.bmi.values,[25,30,40]),np.where(d.male==1,points(bw,[37,40,50]),points(bw,[31.5,35,49])))+d[['male','htn','famhx','inactive']].sum(axis=1).values-1
r=bang>=5
A=(age-50)/10; W=10*d.waist.values/d.height.values-5.5
def spl(u):
 z=lambda a:np.clip(u-a,0,None)**3
 return (z(25)-48/27*z(46)+21/27*z(73))/(48**2*10)
X=np.c_[A,W,d[['male','famhx','htn','inactive']].values,spl(age)-spl(50),A*W]
def predict(train,test,k):
 v=wt[train];v=v/np.mean(v);x=X[train,:k]
 m=np.average(x,axis=0,weights=v);sd=np.sqrt(np.average((x-m)**2,axis=0,weights=v))
 z=np.c_[np.ones(len(v)),(x-m)/sd];coef=np.zeros(k+1)
 for j in range(40):
  eta=z@coef;p=1/(1+np.exp(-eta));h=v*p*(1-p)
  new=np.linalg.solve((z.T*h)@z+np.diag([0]+[1]*k),z.T@(h*eta+v*(y[train]-p)))
  if max(abs(new-coef))<1e-10:break
  coef=new
 else:raise ValueError('IRLS failed')
 return 1/(1+np.exp(-(new[0]+((X[test,:k]-m)/sd)@new[1:])))
def cutoff(p,w,f,floor):
 a=pd.Series(w,index=p).groupby(level=0).sum().sort_index(ascending=False)
 m=a.cumsum()/a.sum()
 return m[m>=f-1e-12].index[0] if floor else (m-f).abs().idxmin()
point=read('estimates').set_index(['analysis','rule'])
details=read('fit_details')
errors=[]
def verify(group,mask,score,flag,rule):
 t=y[mask];v=wt[mask];u=age[mask];acc=(d.ins.values[mask]==1)&(d.usual.values[mask]==1)
 dist=pd.Series(v[~t],index=score[~t]).groupby(level=0).sum()
 f=(dist.cumsum()-.5*dist).reindex(np.unique(score))
 ranks=(dist.cumsum().reindex(f.index).ffill().fillna(0)-.5*dist.reindex(f.index).fillna(0))/dist.sum()
 auc=np.average(ranks.loc[score[t]].values,weights=v[t])
 def pct(a):return 100*np.average(flag[a],weights=v[a])
 vals=dict(auc=auc,referral=pct(v>0),sensitivity=pct(t),young=pct(t&(u<40)),mid=pct(t&(u>=40)&(u<60)),old=pct(t&(u>=60)),gap=pct(t&acc)-pct(t&~acc),found_per1000=1000*np.average(t&flag,weights=v))
 if rule!='Bang':vals['oe']=sum(v[t])/sum(v*score)
 for k,x in vals.items():errors.append(abs(x-point.loc[(group,rule),k]))
pred={}
for g,test in [('forward','HIJ'),('reverse','EFG')]+[('nested',c) for c in 'EFGHIJ']:
 j=np.isin(cy,list(test));i=~j
 loss={};fold={}
 for k in ([6,7,8] if g=='nested' else [6]):
  z=np.zeros(len(y))
  for h in np.unique(cy[i]):z[cy==h]=predict(i&(cy!=h),cy==h,k)
  fold[k]=z
  loss[k]=np.average(-np.log(np.where(y[i],z[i],1-z[i])),weights=wt[i])
 sel=min(loss,key=loss.get)
 for tag,k in [('fixed',6)]+([('selected',sel)] if g=='nested' else []):
  name=['linear','spline','spline_interaction'][k-6]
  rec=details[(details.test==test)&(details.model==name)].iloc[0]
  assert bool(rec.selected)==(k==sel)
  for h,L in loss.items():assert abs(L-rec['loss_'+['linear','spline','spline_interaction'][h-6]])<1e-8
  t=i&y&(age>=60)
  cut=lambda m,f:cutoff(fold[k][m],wt[m],np.average(r[m],weights=wt[m]),f)
  low=cut(i,False);old=min(low,cut(t,True))
  assert max(abs(low-rec.threshold_R0),abs(old-rec.threshold_old_R1))<1e-8
  sc=predict(i,j,k)
  for h,thr in [('R0',low),('R1',old),('R4',0)]:
   flag=sc>=np.where(age[j]>=60,thr,low)
   rule=tag+'_'+h
   if g=='nested':
    v,b=pred.setdefault(rule,(np.zeros(len(y)),np.zeros(len(y),bool)));v[j]=sc;b[j]=flag
   else:verify(g,j,sc,flag,rule)
 if g!='nested':verify(g,j,bang[j],r[j],'Bang')
for rule,(sc,flag) in dict(pred,Bang=(bang,r)).items():verify('nested',wt>0,sc,flag,rule)
assert max(errors)<1e-7
rep=read('replicates').set_index(['analysis','rule','rep']).sort_index()
assert rep.index.is_unique and len(rep)==15000
prev=pd.read_csv(data/'main_archive/bootstrap_full_metrics.csv')
for h,code in [('Bang','Bang'),('fixed_R0','S0'),('fixed_R1','S1'),('fixed_R4','S4')]:
 for metric in ('referral','sensitivity','found_per1000','missed_per1000'):
  diff=abs(rep.loc[('forward',h),metric].values-prev[code+'::overall::'+metric].values*(100 if metric in ['referral','sensitivity'] else 1))
  assert diff.max()<0.0081 and set(np.where(diff>1e-6)[0]+1)<={759}
for rec in read('intervals').itertuples():
 def val(h):return rep.loc[(rec.analysis,h),rec.metric].values
 v=val(rec.rule)-(0 if rec.reference=='absolute' else val(rec.reference))
 assert len(v)==1000 and np.isfinite(v).all()
 q=quantiles(v,n=40,method='inclusive')
 assert max(abs(q[0]-rec.lo),abs(q[-1]-rec.hi))<1e-8
print('Verified',len(errors),'point checks, max error',max(errors),'and',len(read('intervals')),'intervals.')
