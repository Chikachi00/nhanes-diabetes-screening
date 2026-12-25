"""Draw Figures 3, 5 and S5 to S8 from archived summary tables."""
from pathlib import Path
import pandas as pd,reportlab
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
here=Path(__file__).resolve().parent
for name,file in [('R','Vera.ttf'),('B','VeraBd.ttf')]:
 pdfmetrics.registerFont(TTFont(name,str(Path(reportlab.__file__).parent/'fonts'/file)))
def data(k):return pd.read_csv(here/(k+'.csv'))
m=data('intervals').set_index(['analysis','rule','reference','metric'])
f=data('by_cycle').set_index(['test','rule'])
def interval(g,r,ref,k):
 return m.loc[(g,r,ref,k),['estimate','lo','hi']].values
ink='#16191C';gray='#525B63';blue='#0072B2';orange='#D55E00';light='#E6E9EC'
import sys
out=Path(sys.argv[1]) if len(sys.argv)>1 else here
out.mkdir(parents=True,exist_ok=True)
def begin(id):
 global c,main5
 main5=id=="5"
 c=Canvas(str(out/('Figure_'+id+'.pdf')),pagesize=(542.399,477.92) if id=='5' else (612,792),invariant=1)
 c.setTitle('Figure '+id)
 if id=='5':c.translate(0,477.92-792)
 else:text(54,60,'Supplementary Figure '+id,11,ink,True)
def text(x,y,s,n=9,col=ink,b=False,align='left'):
 if (x==435 and align=='mid') or (s.startswith('0.993')):
  width=pdfmetrics.stringWidth(s,'B' if b else 'R',n)
  c.setFillColor(HexColor('#ffffff'));c.rect(x-width/2-1,792-y-2,width+2,n+3,fill=1,stroke=0)
 c.setFillColor(HexColor(col));c.setFont('B' if b else 'R',n)
 {'left':c.drawString,'right':c.drawRightString,'mid':c.drawCentredString}[align](x,792-y,s)
def line(x,y,z,w,col=light,size=.6,dash=False):
 c.setLineWidth(size);c.setStrokeColor(HexColor(col));c.setDash([3,2] if dash else []);c.line(x,792-y,z,792-w);c.setDash([])
def mark(x,y,col,shape=0):
 y=792-y;c.setFillColor(HexColor(col))
 if shape==0:c.circle(x,y,2.8,fill=1,stroke=0)
 if shape==1:c.rect(x-3,y-3,6,6,stroke=0,fill=1)
 if shape==2:
  p=c.beginPath();p.moveTo(x,y+4.5);p.lineTo(x+4,y);p.lineTo(x,y-4.5);p.lineTo(x-4,y);p.close();c.drawPath(p,fill=1,stroke=0)
def ci(scale,y,vals,col,shape=0):
 p,l,h=map(scale,vals)
 line(l,y,h,y,col,1.3)
 for x in [l,h]:line(x,y-2.4,x,y+2.4,col,1)
 mark(p,y,col,shape)
def panel(x,y,letter,title):
 text(x,y,letter.lower(),11,ink,True);text(x+18,y,title,10,ink,False)
def axis(x,y,width,height,ticks,fmt,unit,ref=None):
 sc=lambda v:x+(v-ticks[0])/(ticks[-1]-ticks[0])*width
 for v in ticks:
  if v in [-.01,-3,103]:continue
  xx=sc(v);line(xx,y,xx,y+height,gray if ref==v else light,.8 if ref==v else .5,ref==v)
  text(xx,y+height+13,fmt%v,9.4 if main5 else 8.7,gray,align='mid')
 line(x,y+height,x+width,y+height,gray)
 text(x+width/2,y+height+30,unit,9,ink,False,'mid')
 return sc

base=here.parent/'ranking_budget_stability/results'
S=pd.read_csv(base/'summary_all.csv').set_index('key')
SI=pd.read_csv(base/'budget_simultaneous_intervals.csv').set_index('key')
bc=pd.read_csv(here.parent/'hypertension_budget/results/Figure5_panels_BC.csv')
names=['common','strict_BP','cycle_H','cycle_I','cycle_J','without_H','without_I','without_J']
labels=['Common sample','Strict BP sample','2013–2014','2015–2016','2017–2018','Omit 2013–2014','Omit 2015–2016','Omit 2017–2018']
def pair(sc,y,r,sim=False):
 ci(sc,y-2,[r.estimate,*( [r.simultaneous_lower,r.simultaneous_upper] if sim else [r.normal_lower,r.normal_upper])],blue)
 line(sc(r.percentile_lower),y+2.5,sc(r.percentile_upper),y+2.5,orange,1.1,True)
def budget(k):return 'common::budget::Bang_composite::k'+str(k)+'::'
def label(k):
 x=S.loc[budget(k)+'Bang::referral_pct','estimate']
 return ('All' if k==-1 else '≥'+str(k))+f' ({x:.1f}%)'
def lab(x,y,s):text(x,y+3,s,9.5 if main5 else 9.2,align='right')
main5=False
source=here.parents[1]/'figures/source_data'
ages=pd.read_csv(source/'Figure3_age_differences.csv')
perf=pd.read_csv(source/'FigureS5_strategy_performance.csv')
import pypdfium2 as pdfium
def raster(id,dpi):
 doc=pdfium.PdfDocument(out/f'Figure_{id}.pdf')
 doc[0].render(scale=dpi/72).to_pil().save(out/f'Figure_{id}.png',dpi=(dpi,dpi))
 doc.close()

# Use the same zero reference but different horizontal scales for the two outcomes.
c=Canvas(str(out/'Figure_3.pdf'),pagesize=(441.719,235.319),invariant=1)
c.setTitle('Figure 3')
c.translate(0,235.319-792)
for j,(k,title,x,w,ticks) in enumerate([('sensitivity','Sensitivity',84,141,[-10,0,20,40,60,80,85]),('referral','Referral proportion',275,156,[-13,-10,0,10,17])]):
 text(x-6,15,'ab'[j],11,ink,True)
 text(x+w/2,18,title,10,align='mid')
 scale=lambda a:x+w*(a-ticks[0])/(ticks[-1]-ticks[0])
 line(x,30,x,197,ink,.85);line(x,197,x+w,197,ink,.85)
 line(scale(0),30,scale(0),197,gray,.8,True)
 for val in ticks[:-1]:
  if val==-13:continue
  xx=scale(val);line(xx,197,xx,200,ink,.7);text(xx,211,str(val).replace('-','−'),9,align='mid')
 text(x+w/2,228,'Difference (percentage points)',9.1,align='mid')
 for i,group in enumerate(['young','mid','old']):
  a=ages[(ages.measure==k)&(ages.age_group==group)].iloc[0]
  y=59+54*i
  if j==0:
   text(76,y-1,a.age_label+' years',9,align='right')
   text(76,y+10,f'n = {a.cases} positive',8.5,align='right')
  ci(scale,y,[a.difference_pp,a.lower95_pp,a.upper95_pp],orange)
  xx=scale(a.difference_pp)
  if abs(xx-scale(0))<17:xx=scale(0)+19
  text(xx,y-11,f'{a.difference_pp:+.2f}'.replace('-','−'),9.2,align='mid')
c.save()
raster('3',600)

begin('S5')
for i,(group,heading) in enumerate([('overall','All adults'),('old','Adults aged ≥60 years')]):
 y=119+i*250
 a=perf[perf.group==group]
 text(54,y-25,heading+f'   ·   n = {a.n.iloc[0]:,}, {a.cases.iloc[0]} HbA1c positives',9.5,gray)
 for j,(k,title) in enumerate([('sensitivity','Sensitivity'),('referral','Referral proportion')]):
  x=54+265*j
  panel(x,y,'abcd'[2*i+j],title)
  sc=axis(x+38,y+17,163,139,[0,25,50,75,100],'%d',title+' (%)')
  for ii,(rule,color) in enumerate(zip(['Bang','R0','R1','R4'],[gray,blue,orange,'#00886D'])):
   r=a[(a.strategy==rule)&(a.measure==k)].iloc[0];yy=y+35+34*ii
   lab(x+30,yy,rule)
   ci(sc,yy,[100*r.estimate,100*r.lower95,100*r.upper95],color)
   text(x+243,yy+3,f'{100*r.estimate:.1f}%',9,align='right')
from reportlab.lib.utils import simpleSplit
y=584
for s in ['Points show survey-weighted estimates. Lines show normal-approximation 95% confidence intervals from 1,000 bootstrap replicates of the full analysis. Counts are unweighted.',
          'R4 refers everyone aged ≥60 years. In panels c and d, the estimate and both interval limits are 100%, so no whiskers extend beyond the point.']:
 for line_text in simpleSplit(s,'R',9.5,504):
  text(54,y,line_text,9.5,gray);y+=14
 y+=7
c.save()

begin('5')
text(11,16,'Composite-hypertension Bang comparison   ·   11,624 adults, 348 HbA1c positives',9.5,gray)
panel(11,39,'a','Discrimination across cycles')
panel(279,39,'b','Yield at matched testing budgets')
text(279,54,'Bang cut-off (referral %)',8.9,gray)
sc=axis(107,61,149,148,[-.01,0,.025,.05,.075,.10],'%.3f','Equation − Bang AUC',0)
for i,k in enumerate(names):
 y=74+i*18;lab(100,y,labels[i]);r=S.loc[k+'::auc::equation_minus_composite'];pair(sc,y,r)
 if not i:text(sc(r.estimate),y-8,'+0.052',9.4,align='mid')
sc=axis(360,61,167,148,[-1,0,2,4,6],'%d','Extra positives per 1,000 screened',0)
for i,k in enumerate(range(10,-2,-1)):
 y=68+i*12.2;lab(353,y,label(k));r=SI.loc[budget(k)+'difference::found_per1000']
 ci(sc,y,[r.estimate,r.simultaneous_lower,r.simultaneous_upper],blue,{6:2,5:1}.get(k,0))
 if k==6:text(sc(r.estimate)+7,y-3,'+3.26',9.4)
for x,a,b in [(11,'Solid lines show normal 95% intervals.','Dashed lines show percentile 95% intervals.'),(279,'Simultaneous 95% intervals cover 96 contrasts.','Diamonds mark ≥6 and squares mark ≥5.')]:
 text(x,255,a,9.5,gray);text(x,268,b,9.5,gray)
text(11,288,'History-only Bang comparison   ·   11,848 adults, 356 HbA1c positives',9.5,gray)
panel(11,307,'c','Testing burden of R1 versus R0')
panel(279,307,'d','Access sensitivity gap')
for i,(name,ticks,fmt) in enumerate([('Laboratory referrals',[0,20,40,60,70],'.1f'),('HbA1c positives',[0,.2,.4,.6,.8],'.2f')]):
 y=327+68*i;r=bc[bc.measure==['referrals_per1000','found_per1000'][i]].iloc[0]
 text(17,y,name+' per 1,000',8.9);text(252,y,f'{r.estimate:{fmt}} ({r.lower95:{fmt}} to {r.upper95:{fmt}})',9,align='right')
 sc=axis(18,y+7,231,25,ticks,'%.1f' if i else '%d','',0)
 ci(sc,y+17,[r.estimate,r.lower95,r.upper95],orange)
sc=axis(346,320,178,93,[-15,-10,0,10,15],'%d','Change in sensitivity gap (pp)',0)
for i,k in enumerate(['R0','R1']):
 r=bc[bc.strategy==k].iloc[0];y=350+46*i;lab(340,y,k+' − Bang')
 ci(sc,y,[r.estimate,r.lower95,r.upper95],[blue,orange][i])
 text(435,y-15,f'{r.estimate:+.2f} ({r.lower95:.2f} to {r.upper95:.2f})',9,align='mid')
text(346,456,'Narrower',9,gray);text(524,456,'Wider',9,gray,align='right')
text(11,471,'2013–2018 evaluation   ·   Single HbA1c ≥ 6.5%   ·   1,000 paired bootstrap replicates',9,gray)
c.save()
raster('5',450)

def key(x,y,caption):
 line(x,y,x+18,y,blue,1.3);mark(x+9,y,blue)
 text(x+24,y+3,caption,9.3)
 line(x+238,y,x+256,y,orange,1.2,True)
 text(x+262,y+3,'Pointwise percentile 95% CI'+(' (panel b)' if y==116 else ''),9.3)
begin('S6')
key(55,132,'Pointwise normal 95% CI')
panel(55,177,'a','Discrimination')
panel(328,177,'b','Detection at the ≥5 budget')
for j,(x,w,ticks,fmt,unit,tail) in enumerate([(153,152,[-.01,0,.025,.05,.075,.10],'%.3f','Equation − expanded Bang AUC','auc::equation_minus_composite'),(343,211,[-15,-10,0,10,20,30],'%d','Sensitivity difference (pp)','matched5::difference_Bang_composite::sensitivity_pct')]):
 sc=axis(x,202,w,240,ticks,fmt,unit,0)
 for i,k in enumerate(names):
  y=217+30*i
  if not j:lab(145,y,labels[i])
  pair(sc,y,S.loc[k+'::'+tail])
for i,s in enumerate(['Both panels show paired differences from 1,000 bootstrap replicates. Panel b compares','sensitivity at the referral rate for expanded Bang ≥5. All intervals on this page are','pointwise. Bang uses the expanded hypertension definition and a modified activity mapping.']):
 text(55,505+14*i,s,9.4,gray)
c.save()
begin('S7')
key(53,116,'Simultaneous 95% CI (panel b)')
panel(53,160,'a','Attainable operating points')
panel(307,160,'b','Gains at each Bang budget')
sx=axis(76,185,202,263,[-3,0,20,40,60,80,100,103],'%d','Adults referred for testing (%)')
sy=lambda v:448-(v+3)*263/106
for v in range(0,101,20):
 line(76,sy(v),278,sy(v));lab(71,sy(v),str(v))
line(76,185,76,448,gray)
c.saveState();c.translate(40,792-316);c.rotate(90);text(0,792,'HbA1c-positive adults identified (%)',9,align='mid');c.restoreState()
grid=[]
for n in range(10,61):
 key=f'common::grid::g{n:02d}::';r=S.loc[key+'sensitivity_pct']
 grid.append((sx(S.loc[key+'referral_pct','estimate']),sy(r.estimate),sy(r.percentile_lower),sy(r.percentile_upper)))
p=c.beginPath()
for i,(x,y) in enumerate([(g[0],g[2]) for g in grid]+[(g[0],g[3]) for g in grid[::-1]]):
 (p.lineTo if i else p.moveTo)(x,792-y)
p.close();c.setFillColor(HexColor('#DAEDF7'));c.drawPath(p,fill=1,stroke=0)
for a,b in zip(grid,grid[1:]):line(*a[:2],*b[:2],blue,1.4)
def square(x,y):
 c.setFillColor(HexColor('#ffffff'));c.setStrokeColor(HexColor(gray));c.setLineWidth(.8);c.rect(x-1.45,792-y-1.45,2.9,2.9,fill=1)
sc=axis(383,185,172,263,[-8,0,10,20,30,35],'%d','Equation − Bang sensitivity (pp)',0)
for i,k in enumerate(range(10,-2,-1)):
 pre=budget(k);x=sx(S.loc[pre+'Bang::referral_pct','estimate']);y=sy(S.loc[pre+'Bang::sensitivity_pct','estimate']);square(x,y)
 if k in [4,5,6,7]:text(x+4,y+12,'≥'+str(k))
 y=196+i*21.8;lab(375,y,label(k));pair(sc,y,SI.loc[pre+'difference::sensitivity_pct'],True)
line(149,405,164,405,blue,1.5);text(170,408,'Equation (10–60% grid)',8.5)
square(156,423);text(170,426,'Expanded Bang cut-offs',8.5)
for i,s in enumerate(['The common sample includes 11,624 adults with 348 HbA1c positives. Budgets are retrospective.','In panel a, the band shows pointwise percentile 95% intervals. Bang points are not interpolated.','In panel b, blue intervals cover 96 contrasts simultaneously. Orange intervals are pointwise.','Labels give the Bang cut-off and referral percentage.']):
 text(53,516+14*i,s,9.4,gray)
c.save()
begin('S8')
text(34,88,'NHANES 2007–2018   ·   24,629 adults, 792 with diabetes-range HbA1c',9.5,gray)
panel(34,121,'A','Discrimination across splits')
panel(317,121,'B','Discrimination by held-out cycle')
sc=axis(114,157,171,137,[0,.02,.04,.06,.08],'%.2f','AUC difference vs Bang',0)
for i,(g,label) in enumerate(zip(['forward','reverse','nested'],['Forward','Reverse','Six folds'])):
 y=179+46*i;v=interval(g,'fixed_R0','Bang','auc')
 text(105,y+3,label,8.8,align='right');ci(sc,y,v,blue)
 text(sc(v[0]),y-8,f'{v[0]:+.4f}',8,ink,False,'mid')
for x,s,col,shape in [(404,'Bang',gray,0),(468,'Linear R0',blue,1)]:
 mark(x,140,col,shape);text(x+8,143,s,8)
sc=axis(389,157,179,137,[.70,.74,.78,.82,.86],'%.2f','AUC')
for i,g in enumerate('EFGHIJ'):
 y=168+i*22.5;lo,hi=[sc(f.loc[(g,r),'auc']) for r in ['Bang','fixed_R0']]
 text(381,y+3,f'{2007+2*i}–{2008+2*i}',8.4,align='right')
 line(lo,y,hi,y,'#8197A2',1.3);mark(lo,y,gray);mark(hi,y,blue,1)
panel(34,368,'C','Detection by age')
panel(317,368,'D','Calibration across periods')
for x,s,col,shape in [(41,'Bang',gray,0),(100,'Linear R0',blue,1),(188,'Selected R0',orange,2)]:
 mark(x,390,col,shape);text(x+8,393,s,8.1)
sc=axis(91,407,193,149,[0,20,40,60,80,100],'%d','Sensitivity (%)')
for i,(k,label) in enumerate(zip(['young','mid','old'],['20–39','40–59','≥60'])):
 y=431+50*i;text(84,y+3,label,9,align='right')
 for a,(r,col) in enumerate(zip(['Bang','fixed_R0','selected_R0'],[gray,blue,orange])):
  ci(sc,y+(a-1)*12,interval('nested',r,'absolute',k),col,a)
sc=axis(395,407,174,149,[.4,.6,.8,1,1.2,1.4,1.6,1.8],'%.1f','Observed / expected',1)
text(sc(1),393,'Ideal = 1',8.5,gray,align='mid')
for i,(g,label) in enumerate(zip(['forward','reverse','nested'],['Forward','Reverse','Six folds'])):
 y=431+50*i;v=interval(g,'fixed_R0','absolute','oe')
 text(386,y+3,label,8.8,align='right');ci(sc,y,v,blue)
 text(sc(v[0]),y-9,f'{v[0]:.3f}' + (f' ({v[1]:.3f}–{v[2]:.3f})' if g=='nested' else ''),8.5,ink,False,'mid')
from reportlab.lib.utils import simpleSplit
y=626
for s in [
 'a, b. The linear equation was refitted for each split. Forward training used 2007–2012 and testing used 2013–2018. Reverse evaluation exchanged the periods. Six-fold results pool predictions from one held-out cycle at a time. Panel b shows individual cycle estimates without intervals.',
 'c. Sensitivity among HbA1c-positive adults in each age group (years), pooled across the six outer folds. Selected R0 used the model with the lowest inner-fold log loss. Each model used its own training-derived referral threshold.',
 'd. Ratios below one indicate overprediction. The pooled ratio can mask opposite errors across periods. Bars in a, c and d show pointwise 95% percentile intervals from 1,000 paired survey bootstrap replicates. Samples overlap. All comparisons use self-reported hypertension. See Supplements S28 and S29.']:
 for txt in simpleSplit(s,'R',9.1,544):
  text(34,y,txt,9.1);y+=12.5
 y+=6
assert y<785,y
c.save()