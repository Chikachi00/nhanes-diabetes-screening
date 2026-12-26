"""Supplement S30: USPSTF 2021 comparator, younger positives by access, change in the access gap after age standardisation.
Extract Online Resources 4-6 into one directory, then: python supplement_s30.py ROOT
"""
import sys
import pandas as pd, numpy as np
R=sys.argv[1].rstrip('/')+'/reproducibility/'; A=R
f0=pd.read_csv(R+'main_inputs/full_base.csv'); ev=pd.read_csv(R+'main_archive/evaluation_predictions.csv')
d=f0.merge(ev.drop(columns='cycle'),on='SEQN'); d['y']=(d.hba1c>=6.5)*1; d['high']=((d.ins==1)&(d.usual==1))*1
d['ag']=np.where(d.age<40,0,np.where(d.age<60,1,2))
M=np.loadtxt(A+'main_inputs/replicate_multipliers.csv',delimiter=',',skiprows=1,dtype=str);keys=[k.strip('"') for k in M[:,0]];M=np.char.strip(M[:,1:],'"').astype(float)
ix={k:i for i,k in enumerate(keys)};k=np.array([ix[f'{c}/{int(s)}/{int(u)}'] for c,s,u in zip(d.cycle,d.strata,d.psu)])
W=d.wt.values;y=d.y.values.astype(float);ag=d.ag.values;h=d.high.values;age=d.age.values
P=pd.read_csv(A+'main_archive/bootstrap_parameters.csv')
X=np.column_stack([np.ones(len(d)),age/10-5,10*(d.waist/d.height-.55),d.male,d.famhx,d.htn,d.inactive])
US=((d.age.between(35,70))&(d.bmi>=25)).values*1.;B=d.Bang.values*1.
def rate(w,x,m): return 100*(w*m)@x/(w@m)
def match(p,w,t):
    o=np.argsort(-p);en=np.r_[np.flatnonzero(np.diff(p[o])),len(o)-1];s=np.cumsum(w[o])[en]/w.sum();return (p>=p[o[en[np.argmin(abs(s-t))]]])*1.
def f(w,b,t0,t1):
    p=1/(1+np.exp(-X@b));R0=(p>=t0)*1.;R1=np.where(age>=60,p>=t1,p>=t0)*1.
    Q=match(p,w,(w@US)/w.sum());o={}
    for n,x in dict(Bang=B,R0=R0,R1=R1,US=US,EqUS=Q).items():
        o[n,'sens']=rate(w,x,y);o[n,'ref']=rate(w,x,np.ones(len(y)));o[n,'ppv']=rate(w,y,x)
        for q in(1,0): o[n,'s%d'%q]=rate(w,x,y*(h==q));o[n,'r%d'%q]=rate(w,x,(h==q)*1.);o[n,'y%d'%q]=rate(w,x,y*(h==q)*(ag==0));o[n,'yr%d'%q]=rate(w,x,1.*(h==q)*(ag==0))
        for g in range(3): o[n,'a%d'%g]=rate(w,x,y*(ag==g))
        o[n,'gap']=o[n,'s1']-o[n,'s0'];o[n,'yg']=o[n,'y1']-o[n,'y0']
        sh=np.array([(w*y)@(ag==g) for g in range(3)]);sh=sh/sum(sh)
        o[n,'std']=sum(sh[g]*(rate(w,x,y*(h==1)*(ag==g))-rate(w,x,y*(h==0)*(ag==g))) for g in range(3))
        o[n,'c-s']=o[n,'gap']-o[n,'std']
    for a_,b_ in(('R0','Bang'),('US','Bang'),('EqUS','US'),('R1','Bang'),('US','R0')):
        for m in('sens','ref','gap','std','yg','y0','y1'): o[a_+'-'+b_,m]=o[a_,m]-o[b_,m]
    return o
b0=np.array([-5.18624341294669,.326735063668154,.961234496119346,.648480842884934,.564755920095949,.0220416394625756,.186399703875562])
pt=pd.Series(f(W,b0,.0226066486079378,.0146842826265368))
reps=pd.DataFrame([f(W*M[k,i],P.iloc[i,1:8].values.astype(float),P.THRESHOLD[i],P.THRESHOLD_OLD[i]) for i in range(1000)])
se=reps.std();r=pd.DataFrame(dict(e=pt,lo=pt-1.96*se,hi=pt+1.96*se,pl=reps.quantile(.025),ph=reps.quantile(.975),n=reps.notna().sum()))
r.to_csv("S30_results.csv"); print(r.round(2).to_string())
yp=(y==1)&(ag==0)
print([(int((yp&(h==q)).sum()),int(d.Bang[yp&(h==q)].sum()),int(d.S0[yp&(h==q)].sum())) for q in(1,0)])
