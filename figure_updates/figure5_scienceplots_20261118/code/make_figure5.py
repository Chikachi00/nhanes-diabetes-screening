"""Render the revised Figure 5 from frozen aggregate exports only.

Usage: python code/make_figure5.py [repository_snapshot]
When no snapshot is supplied, use the bundled source_data exports.
No participant-level records or model refitting are used.
"""
from pathlib import Path
import sys, os, tempfile, json, hashlib, shutil
os.environ.setdefault('MPLCONFIGDIR', str(Path(tempfile.gettempdir())/'nhanes-figure5-20261118'))
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import scienceplots
plt.style.use(["science", "no-latex"])
from matplotlib.lines import Line2D
from PIL import Image

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'source_data'; DATA.mkdir(exist_ok=True)
FILES={
 'summary_all.csv':'analysis/ranking_budget_stability/results/summary_all.csv',
 'budget_simultaneous_intervals.csv':'analysis/ranking_budget_stability/results/budget_simultaneous_intervals.csv',
 'sample_coverage.csv':'analysis/ranking_budget_stability/results/sample_coverage.csv',
 'Figure5_panels_BC.csv':'analysis/hypertension_budget/results/Figure5_panels_BC.csv',
}
if len(sys.argv)>1:
    repo=Path(sys.argv[1])
    for name,rel in FILES.items(): shutil.copyfile(repo/rel,DATA/name)
S=pd.read_csv(DATA/'summary_all.csv').set_index('key')
SI=pd.read_csv(DATA/'budget_simultaneous_intervals.csv').set_index('key')
BC=pd.read_csv(DATA/'Figure5_panels_BC.csv')
blue='#31556F'; orange='#333333'; grey='#555555'; light='#DADADA'; green='#333333'
plt.rcParams.update({'font.family':'serif','font.serif':['DejaVu Serif'],'font.size':11.5,
 'savefig.bbox':None,'axes.labelsize':11.5,'axes.titlesize':12,'axes.linewidth':0.65,
 'xtick.minor.visible':False,'ytick.minor.visible':False,'xtick.top':False,'ytick.right':False,'axes.spines.top':False,
 'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none',
 'axes.edgecolor':'#606970','xtick.color':'#30383E','ytick.color':'#30383E'})

scenarios=['common','strict_BP','cycle_H','cycle_I','cycle_J','without_H','without_I','without_J']
labels=['Common sample','Strict BP sample','2013–2014','2015–2016','2017–2018',
 'Omit 2013–2014','Omit 2015–2016','Omit 2017–2018']
records=[]
for sample,label in zip(scenarios,labels):
    r=S.loc[sample+'::auc::equation_minus_composite']
    records.append(dict(panel='A',label=label,key=r.name,estimate=r.estimate,
      lower=r.normal_lower,upper=r.normal_upper,interval='normal 95%',
      percentile_lower=r.percentile_lower,percentile_upper=r.percentile_upper))
for t in range(10,-2,-1):
    p=f'common::budget::Bang_composite::k{t}'
    r=SI.loc[p+'::difference::found_per1000']
    budget=S.loc[p+'::Bang::referral_pct','estimate']
    eqbudget=S.loc[p+'::Equation::referral_pct','estimate']
    records.append(dict(panel='B',label='All referred' if t==-1 else f'≥{t}',key=r.name,
      estimate=r.estimate,lower=r.simultaneous_lower,upper=r.simultaneous_upper,
      interval='simultaneous 95% across declared 96 contrasts',
      percentile_lower=r.percentile_lower,percentile_upper=r.percentile_upper,
      bang_referral_pct=budget,equation_referral_pct=eqbudget,
      residual_budget_pp=eqbudget-budget))
for r in BC.to_dict('records'):
    records.append(dict(panel='C' if r['panel']=='B' else 'D',
      label=r['measure'] if r['panel']=='B' else r['strategy']+' − Bang',
      estimate=r['estimate'],lower=r['lower95'],upper=r['upper95'],interval=r['interval']+' 95%'))
pd.DataFrame(records).to_csv(DATA/'Figure5_plotted_values.csv',index=False)

def title(fig,x,y,letter,text,letters):
    fig.text(x,y,(letter+'  ' if letters else '')+text,weight='normal',fontsize=12,va='bottom')

def make(letters):
    fig=plt.figure(figsize=(9.6,8.8),facecolor='white')
    fig.text(.07,.973,'Composite-hypertension Bang comparison · common sample n = 11,624, 348 HbA1c positives',fontsize=11.5,color=grey)
    title(fig,.07,.925,'A','Discrimination across cycles',letters)
    title(fig,.585,.925,'B','Yield at matched testing budgets',letters)
    a=fig.add_axes([.22,.59,.275,.30])
    for y,sn in zip(range(7,-1,-1),scenarios):
        r=S.loc[sn+'::auc::equation_minus_composite']
        a.plot([r.normal_lower,r.normal_upper],[y+.07,y+.07],color=blue,lw=1.1)
        a.scatter(r.estimate,y+.07,color=blue,s=25,zorder=4)
        a.plot([r.percentile_lower,r.percentile_upper],[y-.12,y-.12],color=grey,lw=1.0,ls='--')
    a.axvline(0,color=grey,lw=.9,ls=':')
    a.set(xlim=(-.006,.103),ylim=(-.6,7.7),yticks=range(7,-1,-1),yticklabels=labels,
      xticks=[0,.025,.05,.075,.10],xlabel='Equation − Bang AUC')
    a.set_xticklabels(['0','.025','.050','.075','.100'])
    a.tick_params(axis='y',length=0);a.spines['left'].set_visible(False)
    a.grid(axis='x',color='white',lw=0)
    a.text(.0523,7.45,'+0.052',color=grey,ha='center',weight='normal',fontsize=11.5)
    a.axhline(5.5,color=light,lw=.5);a.axhline(2.5,color=light,lw=.5)
    fig.text(.07,.467,'Solid with circles: normal 95% intervals\nDashed: percentile 95% intervals',fontsize=11.5,color=grey)

    b=fig.add_axes([.738,.59,.233,.30])
    ys=list(range(11,-1,-1));ticks=[]
    for y,t in zip(ys,range(10,-2,-1)):
        p=f'common::budget::Bang_composite::k{t}'
        r=SI.loc[p+'::difference::found_per1000']
        budget=S.loc[p+'::Bang::referral_pct','estimate']
        col=blue
        mark='D' if t==6 else 's' if t==5 else 'o'
        b.plot([r.simultaneous_lower,r.simultaneous_upper],[y,y],color=col,lw=1.1)
        b.scatter(r.estimate,y,color=col,marker=mark,s=28 if t in [5,6] else 20,zorder=4)
        ticks.append(f'All ({budget:.1f}%)' if t==-1 else f'≥{t} ({budget:.1f}%)')
        if t==6: b.text(r.estimate,y+.31,'+3.26',ha='center',color=grey,weight='normal',fontsize=11)
    b.axvline(0,color=grey,lw=.9,ls=':')
    b.set(xlim=(-1.25,6.3),ylim=(-.6,11.75),yticks=ys,yticklabels=ticks,
      xticks=[-1,0,2,4,6],xlabel='Additional positives\nper 1,000 screened')
    b.tick_params(axis='y',length=0);b.spines['left'].set_visible(False)
    b.grid(axis='x',color='white',lw=0)
    for label,t in zip(b.get_yticklabels(),range(10,-2,-1)):
        if t in (5,6):label.set_weight('normal');label.set_color('#222222')
    fig.text(.585,.893,'Bang cut-off (referral %)',fontsize=11.5,color=grey)
    fig.text(.585,.467,'Whiskers: simultaneous 95% intervals\nAll integer cut-offs and boundaries shown',fontsize=11.5,color=grey)

    fig.add_artist(Line2D([.07,.971],[.43,.43],transform=fig.transFigure,color=light,lw=1))
    fig.text(.07,.398,'Original history-only Bang comparison · n = 11,848, 356 HbA1c positives',fontsize=11.5,color=grey)
    title(fig,.07,.363,'C','Testing burden of R1 versus R0',letters)
    title(fig,.585,.363,'D','Access sensitivity gap',letters)
    for pos,measure,label,xmax,fmt,col in [
       (.263,'referrals_per1000','Laboratory referrals',72,'.1f',orange),
       (.109,'found_per1000','HbA1c positives',.82,'.2f',green)]:
        ax=fig.add_axes([.085,pos,.398,.055])
        r=BC[BC.measure==measure].iloc[0]
        ax.plot([r.lower95,r.upper95],[0,0],color=col,lw=1.1)
        ax.scatter(r.estimate,0,color=col,s=32,zorder=4)
        ax.axvline(0,color=grey,ls=':',lw=.8)
        ax.set(xlim=(-xmax*.025,xmax),ylim=(-.5,.5),yticks=[],xlabel='Per 1,000 screened')
        ax.spines['left'].set_visible(False)
        if measure=='referrals_per1000': ax.set_xticks([0,20,40,60])
        else: ax.set_xticks([0,.2,.4,.6,.8])
        fig.text(.085,pos+.063,label,fontsize=11.5)
        fig.text(.483,pos+.063,f'{r.estimate:{fmt}} ({r.lower95:{fmt}} to {r.upper95:{fmt}})',
          fontsize=11.5,ha='right',color=col)
    d=fig.add_axes([.705,.155,.266,.19])
    for y,strategy,col in [(1,'R0',blue),(0,'R1',orange)]:
        r=BC[BC.strategy==strategy].iloc[0]
        d.plot([r.lower95,r.upper95],[y,y],color=col,lw=1.1)
        d.scatter(r.estimate,y,color=col,s=30,zorder=4)
        d.text(0,y+.25,f'{r.estimate:+.2f} ({r.lower95:.2f} to {r.upper95:.2f})',ha='center',color=col,fontsize=11)
    d.axvline(0,color=grey,lw=.9,ls=':')
    d.set(xlim=(-16,16),ylim=(-.5,1.65),yticks=[1,0],yticklabels=['R0 − Bang','R1 − Bang'],
      xticks=[-10,0,10],xlabel='Change in sensitivity gap (pp)')
    d.spines['left'].set_visible(False);d.tick_params(axis='y',length=0)
    fig.text(.705,.075,'← Narrower                     Wider →',fontsize=11,color=grey)
    fig.text(.07,.018,'2013–2018 evaluation · Single HbA1c ≥ 6.5% · Paired 1,000-replicate estimates',fontsize=11.5,color=grey)
    return fig

for letters,folder in [(False,'Production_no_panel_letters'),(True,'Review_with_panel_letters')]:
    out=ROOT/folder;out.mkdir(exist_ok=True)
    f=make(letters)
    f.savefig(out/'Figure 5.png',dpi=450,facecolor='white')
    f.savefig(out/'Figure 5.pdf',facecolor='white')
    f.savefig(out/'Figure 5.svg',facecolor='white')
    with Image.open(out/'Figure 5.png') as im:
        im=im.convert('RGB')
        im.save(out/'Figure 5.png',dpi=(450,450))
        im.save(out/'Figure 5.tif',compression='tiff_lzw',dpi=(450,450))
    plt.close(f)
metadata={'width_px':4320,'height_px':3960,'dpi':450,'colour_mode':'RGB',
 'native_size_inches':[9.6,8.8],'minimum_native_font_pt':11.5,
 'minimum_font_at_180mm_width_pt':11.5*(180/25.4)/9.6,
 'style':['science','no-latex'],'scienceplots_version':scienceplots.__version__ if hasattr(scienceplots,'__version__') else '2.2.2','participant_level_data_used':False,'models_refitted':False,
 'source_files':{name:{'original_path':rel,'sha256':hashlib.sha256((DATA/name).read_bytes()).hexdigest()} for name,rel in FILES.items()}}
(ROOT/'figure_metadata.json').write_text(json.dumps(metadata,indent=2),encoding='utf-8')
print('Figure 5 rendered in four formats; production and labelled review variants.')
