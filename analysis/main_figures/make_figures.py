"""Main-text Figures 1-6 from frozen aggregate results.
Usage: python make_figures.py ROOT KNHANES_RESULTS_CSV OUT   (ROOT = Supplementary Materials 4-6 extracted together)"""
import sys, pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
R,K,O=sys.argv[1:4]
plt.rcParams.update({'font.family':['Arial','Liberation Sans'],'font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.8,
 'xtick.major.width':.8,'ytick.major.width':.8,'pdf.fonttype':42,'svg.fonttype':'none'})
BL,OR,GR,PK,GY='#0072B2','#D55E00','#009E73','#CC79A7','#555555'
def save(f,n):
    f.savefig(f'{O}/{n}.png',dpi=600); f.savefig(f'{O}/{n}.pdf')
    from PIL import Image; Image.open(f'{O}/{n}.png').convert('RGB').save(f'{O}/{n}.tif',compression='tiff_lzw',dpi=(600,600)); plt.close(f)
def tag(a,s,x=0,y=1.06): a.text(x,y,f'({s})',transform=a.transAxes,fontweight='bold',fontsize=10,va='bottom',ha='left')
mn=lambda v,_=None:f'{v:g}'.replace('-','−')
S=R+'/figures/source_data/'
# Figure 1
f=plt.figure(figsize=(7.1,6.3));a=f.add_axes([0,0,1,1]);a.axis('off');a.set_xlim(0,100);a.set_ylim(0,100)
def box(x,y,w,h,t,fs=7.4):
    a.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0,rounding_size=.7',fc='white',ec=GY,lw=.9)); a.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=fs,linespacing=1.35)
c=pd.read_csv(S+'Figure1_displayed_exclusions.csv'); 
N={p:c[c.period==p].n.tolist()[:6] for p in c.period.unique()}; dev=[k for k in N if k.startswith('dev')][0]; ev=[k for k in N if k!=dev][0]
assert N[dev]==[30442,29353,16903,14453,13645,12781] and N[ev]==[29400,28061,16137,13323,12699,11848]
cols=[('Development\nNHANES 2007–2012',N[dev],[0,0,0,479,477,436]),('Evaluation\nNHANES 2013–2018',N[ev],[0,0,0,390,389,356]),('External validation\nKNHANES 2014–2018',[39199,37306,29387,25600,24368,21704],[0,0,0,892,892,768])]
st=['Interviewed participants','Examined, positive weight','Age ≥20 years, no recorded pregnancy','No diagnosed diabetes','Measured HbA1c; access known','Complete score inputs']
for j,(h,n,pos) in enumerate(cols):
    x=2+j*33;w=30;a.text(x+w/2,97.5,h,ha='center',va='center',fontweight='bold',fontsize=8.5)
    for i in range(6):
        y=84-i*13; t=(st[i] if not(j==2 and i==4) else 'Measured HbA1c')+f'\nN = {n[i]:,}'+(f'; positive = {pos[i]}' if pos[i] else '')
        if i: t+=f'\nExcluded: {n[i-1]-n[i]:,}'
        box(x,y,w,9.4,t)
        if i<5: a.annotate('',xy=(x+w/2,y-3.5),xytext=(x+w/2,y),arrowprops=dict(arrowstyle='-|>',color=GY,lw=1,mutation_scale=9,shrinkA=0,shrinkB=0))
a.text(50,15.3,'Separate NHANES evaluation branches (not additive)',ha='center',fontweight='bold',fontsize=8.5)
for j,t in enumerate(['Fasting tests, 2013–2018\nN = 5,659','Three glycaemic tests, 2013–2016\nN = 3,265','Multiple imputation, 2013–2018\nN = 12,724; positive = 390']): box(2+j*33,5,30,7.6,t)
save(f,'Figure_1')
# Figure 2
d=pd.read_csv(S+'Figure2_case_score_distribution.csv');f,ax=plt.subplots(1,2,figsize=(7.1,3),sharey=True)
for k,(g,n,s,col,t) in enumerate([('high',251,69.5,BL,'Higher access'),('low',105,53.8,OR,'Lower access')]):
    a=ax[k];q=d[(d.group==g)&d.score.between(1,9)];a.axvspan(4.5,9.6,color='#EFF0F2',zorder=0);a.axvline(4.5,color='#333',ls='--',lw=1)
    a.bar(q.score,q.weighted_case_share_pct,.76,color=col,zorder=2);a.set(xlim=(.4,9.6),ylim=(0,34),xticks=range(1,10),xlabel='Bang score');a.tick_params(labelleft=True)
    a.set_title(f'{t}\nn = {n}; sensitivity = {s}%',fontsize=8.5);a.text(4.7,31.5,'Score ≥5 (referred)',fontsize=7.5);tag(a,'AB'[k],-.12)
    assert abs(q[q.score>=5].weighted_case_share_pct.sum()-s)<.06
ax[0].set_ylabel('Weighted share of positive cases (%)');f.tight_layout(w_pad=2);save(f,'Figure_2')
# Figure 3
d=pd.read_csv(S+'Figure3_age_differences.csv');f,ax=plt.subplots(1,2,figsize=(7.1,2.6),sharey=True)
for k,(m,t,lim,tk) in enumerate([('sensitivity','Sensitivity',(-12,84),[0,20,40,60,80]),('referral','Referral proportion',(-14,17),[-10,-5,0,5,10,15])]):
    a=ax[k];q=d[d.measure==m].reset_index();y=[2,1,0];a.axvline(0,color=GY,ls='--',lw=1)
    a.errorbar(q.difference_pp,y,xerr=[q.difference_pp-q.lower95_pp,q.upper95_pp-q.difference_pp],fmt='o',color=OR,capsize=3,ms=5.5,lw=1.5)
    for v,yy in zip(q.difference_pp,y):
        # Keep the older-age labels entirely to the right of the zero line.
        label_x = (lim[1]-lim[0])*.093 if yy==0 else v
        a.text(label_x,yy+.16,f'{v:+.2f}'.replace('-','−'),ha='center',va='bottom',bbox=dict(fc='white',ec='none',pad=.6))
    a.set(xlim=lim,ylim=(-.5,2.6),xticks=tk,xlabel='R1 − Bang (percentage points)');a.xaxis.set_major_formatter(mn);a.set_title(t,fontsize=8.5);tag(a,'AB'[k],-.02 if k else -.3)
ax[0].set_yticks([2,1,0],['20–39 years\n43 positives','40–59 years\n145 positives','≥60 years\n168 positives']);f.tight_layout(w_pad=2);save(f,'Figure_3')
# Figure 4
d=pd.read_csv(S+'Figure4_calibration_curves.csv');print(d.method.unique());f,ax=plt.subplots(1,3,figsize=(7.1,2.75),sharey=True)
sc=100 if d.predicted.max()<=1 else 1
for k,(m,t,col,tx) in enumerate(zip(d.method.unique(),['Original','Intercept update','Intercept and slope update'],[BL,PK,GR],['O:E = 0.707\nSlope = 0.801','O:E = 1.002\nSlope = 0.800','O:E = 0.999\nSlope = 0.978'])):
    a=ax[k];q=d[(d.method==m)&(d.predicted*sc<=12.3)];a.plot([0,12],[0,12],'--',color=GY,lw=1);a.fill_between(q.predicted*sc,q.lower95*sc,q.upper95*sc,color=col,alpha=.18,lw=0);a.plot(q.predicted*sc,q.observed_curve*sc,color=col,lw=1.7)
    a.set(xlim=(0,12),ylim=(0,12),xticks=[0,4,8,12],yticks=[0,4,8,12]);a.set_title(t,fontsize=8.5);a.text(.05,.95,tx,transform=a.transAxes,va='top',fontsize=7.5);tag(a,'ABC'[k],-.1,1.1);a.tick_params(labelleft=True)
ax[1].set_xlabel('Predicted probability (%)');ax[0].set_ylabel('Observed positivity (%)');f.tight_layout(w_pad=1.5);save(f,'Figure_4')
# Figure 5
b=pd.read_csv(R+'/figure_updates/figure5_scienceplots_20261118/source_data/Figure5_plotted_values.csv')
f,ax=plt.subplots(1,2,figsize=(7.1,3.7));a=ax[0];q=b[b.panel=='A'].reset_index(drop=True)
for i,r in q.iterrows():
    a.errorbar(r.estimate,-i,xerr=[[r.estimate-r.lower],[r.upper-r.estimate]],fmt='o',color=BL,capsize=2.5,ms=5,lw=1.4,label='Normal 95%' if i==0 else None)
    a.plot([r.percentile_lower,r.percentile_upper],[-i-.25]*2,'--',color=OR,lw=1.3,label='Percentile 95%' if i==0 else None)
a.axvline(0,color=GY,ls='--',lw=1);a.set_yticks([-i for i in q.index],q.label);a.set(xlim=(-.008,.104),xticks=[0,.025,.05,.075,.1],ylim=(-7.7,.6),xlabel='Equation − Bang AUC');a.set_title('Discrimination',fontsize=8.5);tag(a,'A',-.42,1.02)
a.legend(loc='upper center',bbox_to_anchor=(.4,-.17),ncol=2,frameon=False,fontsize=7.5)
a=ax[1];q=b[b.panel=='B'].reset_index(drop=True)
for i,r in q.iterrows():
    a.errorbar(r.estimate,-i,xerr=[[r.estimate-r.lower],[r.upper-r.estimate]],fmt={'≥6':'D','≥5':'s'}.get(r.label,'o'),color=BL,capsize=2.5 if r.upper>r.lower else 0,ms=5.5 if r.label in('≥5','≥6') else 4.5,lw=1.4)
    if r.label in('≥5','≥6'):a.text(r.estimate,-i+.3,f'{r.estimate:+.2f}',ha='center',va='bottom',fontsize=7.5)
a.axvline(0,color=GY,ls='--',lw=1);a.set_yticks([-i for i in q.index],[f"{l if l.startswith('≥') else 'All'} ({p:.1f}%)" for l,p in zip(q.label,q.bang_referral_pct)]);a.set(xlim=(-1.1,6.2),xticks=range(-1,7),ylim=(-11.6,.8),xlabel='Extra positives per 1,000 screened');a.xaxis.set_major_formatter(mn);a.set_title('Yield at Bang cut-off (referral %)',fontsize=8.5);tag(a,'B',-.36,1.02)
f.tight_layout(w_pad=1.5);save(f,'Figure_5')
# Figure 6
k=pd.read_csv(K);f,ax=plt.subplots(1,2,figsize=(7.1,3),sharey=True);ag=['overall','20-39','40-59','>=60']
for j,(m,t,lim) in enumerate([('sensitivity','Sensitivity',(-36,38)),('referral','Referral proportion',(-24,6))]):
    a=ax[j];a.axvline(0,color=GY,ls='--',lw=1)
    for off,c,col,lab,mk in((.14,'R0 - Bang',OR,'R0 at its original cut-off','o'),(-.14,'Matched - Bang',BL,"Equation matched to Bang's overall referral",'s')):
        q=k[(k.strategy==c)&(k.measure==m)].set_index('age').loc[ag];y=np.arange(3,-1,-1)+off
        a.errorbar(q.estimate,y,xerr=[q.estimate-q.normal_low,q.normal_high-q.estimate],fmt=mk,color=col,capsize=2.5,ms=5,lw=1.4,label=lab)
        for e,l,h,yy in zip(q.estimate,q.normal_low,q.normal_high,y):
            # Put the overall sensitivity label outside the left CI endpoint.
            left = j==0 and c=='R0 - Bang' and yy>3
            dx=(lim[1]-lim[0])*.022
            a.text(l-dx if left else h+dx,yy,(f'{e:+.1f}' if abs(e)>=.05 else '0.0').replace('-','−'),ha='right' if left else 'left',va='center',fontsize=7,color=col,bbox=dict(fc='white',ec='none',pad=.4),zorder=1.5)
    a.set(xlim=lim,ylim=(-.5,3.5),xlabel='Difference from Bang (percentage points)');a.xaxis.set_major_formatter(mn);a.set_title(t,fontsize=8.5);tag(a,'AB'[j],-.02 if j else -.33,1.02)
ax[0].set_yticks([3,2,1,0],['All adults\n768 positives','20–39 years\n67 positives','40–59 years\n326 positives','≥60 years\n375 positives'])
hs,ls=ax[0].get_legend_handles_labels();f.tight_layout(w_pad=2,rect=(0,.07,1,1));f.legend(hs,ls,loc='lower center',ncol=2,frameon=False,fontsize=7.5);save(f,'Figure_6')
