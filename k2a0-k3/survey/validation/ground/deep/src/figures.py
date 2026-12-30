"""Diagnostic plots and held-out summary."""
from pathlib import Path
import numpy as np,pandas as pd,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import dates as md
from matplotlib.lines import Line2D
from matplotlib.ticker import ScalarFormatter
navy='#172f48';teal='#007970';red='#be4b23';grey='#617487';bg='#dfe7eb'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':bg,'axes.labelcolor':navy,'xtick.color':grey,'ytick.color':grey,'text.color':navy,'axes.titleweight':'bold','axes.titlepad':12,'figure.dpi':115,'savefig.dpi':155})
def save(name):
 plt.savefig('plots/'+name+'.png',bbox_inches='tight',pad_inches=.2,facecolor='white')
 plt.close()
def grid(a,axis='y'):
 a.grid(axis=axis,color=bg,lw=.65);a.set_axisbelow(True)
read=lambda x:pd.read_csv('results/'+x+'.csv')
z=read('tau_tracks').groupby('mjd').mean(numeric_only=True)
v=np.load('results/v1096.npz')
a,b=plt.subplots(1,2,figsize=(10.8,4.9),gridspec_kw={'width_ratios':[1.35,1]},layout='constrained')[1]
for j,(day,r) in enumerate(z[z.resolved==1].iterrows()):
 i=list(v['mjd']).index(day);x=v['x'];cc=v['cc'][i]
 cc=(cc-cc.min())/(cc.max()-cc.min())*.82+4-j
 a.plot(x,cc,c=navy,lw=1.4)
 for y,col in zip([r.mid-r.split/2,r.central,r.mid+r.split/2],[teal,red,teal]):
    a.scatter(y,np.interp(y,x,cc),color=col,s=34,zorder=3,edgecolor='white',lw=.6)
a.set(xlim=(-122,155),yticks=np.arange(5)+.32,yticklabels=list(z[z.resolved==1].index)[::-1],xlabel='Heliocentric velocity  (km/s)',ylabel='APOGEE visit  (MJD)')
a.set_title('V1096 Tau  •  Five resolved visits',loc='left')
a.legend(handles=[Line2D([],[],marker='o',ls='',color=c,label=l) for l,c in [('Central line system',red),('Side systems',teal)]],loc='upper center',bbox_to_anchor=(.5,-.16),frameon=False,ncol=2,fontsize=9)
g=read('tau_lines').groupby('mjd').gain3_min.min()
b.barh(np.arange(10),g,color=np.where(g>2,teal,'#adc0ce'),height=.6)
b.axvline(2,ls='--',c=red,lw=1.2)
b.set(yticks=np.arange(10),yticklabels=g.index,xlabel='Minimum held-out error reduction  (%)')
b.set_title('Three profiles versus two',loc='left');b.invert_yaxis();grid(b,'x')
save('v1096')
z=read('window');dates=pd.to_datetime(z.date_16UTC).to_numpy();sel=z.date_16UTC.isin(read('paired').date_16UTC)
fig,(a,b)=plt.subplots(2,1,figsize=(10.4,5.5),sharex=True,gridspec_kw={'height_ratios':[1.6,1]},layout='constrained')
for lab,c,pre in [('Triple',navy,'triple'),('2+2',teal,'two_pairs')]:
 vals=z.filter(regex='^'+pre).to_numpy();a.fill_between(dates,vals.min(1),vals.max(1),color=c,alpha=.16)
 a.plot(dates,np.median(vals,axis=1),c=c,label=lab,lw=1.6)
a.set_title('StKM 1-1369  •  Six fits per architecture',loc='left')
a.set_ylabel('C minus A  (km/s)');a.legend(loc='upper right',ncol=2,frameon=False);grid(a)
b.plot(dates,z.min_split.values,c=navy,lw=1.5)
b.scatter(dates[sel],z.min_split[sel],color=red,s=36,edgecolor='white',zorder=3,label='Paired visits')
b.axhline(2,c=grey,lw=1,ls='--');b.set_ylabel('Smallest C to A or B\ngap  (km/s)');b.set_xlabel('2027 at 16 UTC   •   Bands span six fits per architecture')
b.set_xticks(pd.to_datetime(['2027-'+s for s in ['04-15','05-01','05-15','06-01','06-15','07-01','07-15','07-31']]))
b.xaxis.set_major_formatter(md.DateFormatter('%b %d'));b.legend(frameon=False,loc='upper center',bbox_to_anchor=(.35,1.08));grid(b)
save('stkm')
p=read('physical');p=p[p.cap==.88];s=read('limits');j=read('pi/joint')
fig,(a,b)=plt.subplots(1,2,figsize=(11,4.2),layout='constrained',gridspec_kw={'width_ratios':[.93,1.2]})
for i,(k,ss) in enumerate([(k,c) for k in ('hd','gj') for c in ('field','free','wide')]):
 for q,mark,col,title,off in [(p,'o',teal,'Nominal limits',-.09),(s,'s',red,'Tighter limits',.09)]:
    x=q[(q.target==k)&(q.scan==ss)].delta_BIC
    if len(x):a.scatter(x.iloc[0],i+off,s=50,color=col,marker=mark,label=title if i==0 else None,zorder=3)
a.set(ylim=(5.65,-.65),yticks=range(6),yticklabels=['HD 100269   controls','free','wide','GJ 490 A   controls','free','wide'],xlim=(-7.3,13.2),xlabel='ΔBIC    •    positive favors the extra orbit')
a.axvline(0,lw=1,color=navy);a.axhline(2.5,c=bg,lw=1);a.legend(frameon=False,ncol=2,loc='upper center',bbox_to_anchor=(.5,-.19),fontsize=9)
a.set_title('Physically linked orbit',loc='left');grid(a,'x')
d=read('hd188164_gamma')
for use,col,label in [(False,'#cd7750','Small velocity separation'),(True,teal,'Separation above 20 km/s')]:
 y=d[d.used==use];b.scatter(2017.5+y.t/365.25,y.gamma_after_outer,s=22,c=col,alpha=.85,label=label,lw=0)
b.plot(2017.5+d.t.values/365.25,d.trend.values,lw=1.7,c=navy)
b.set(xlabel='Julian year',ylabel='System velocity after 648 d term  (km/s)')
b.set_title('HD 188164  •  Sensitivity to blending',loc='left');grid(b)
b.legend(frameon=False,loc='lower right',fontsize=9)
save('joint')
s=read('blind')
if len(s)!=30:print('Waiting for remaining prediction tests');exit()
I=json.load(open('raw/inits.json'))
names=dict(hd='HD 100269',gj='GJ 490 A',tau='V1096 Tau',st='StKM 1-1369',nu='ν¹ Col',long='HD 188164')
fig,(a,b)=plt.subplots(1,2,figsize=(10.8,4.6),sharey=True,layout='constrained')
rows=[]
for y,(k,name) in enumerate(names.items()):
 d=s[s.target==k];ok=d.k2_ok&d.k3_ok;r=d[ok];p=I[k]['model']['elements'][2][0]
 rows.append(dict(target=name,trial=p,n_folds=len(d),converged=len(r),near_all=d.within_5pct.sum(),near_converged=r.within_5pct.sum(),wins=(r.ratio<1).sum(),near_wins=(r.within_5pct&(r.ratio<1)).sum(),aggregate=r.Q3.sum()/r.Q2.sum() if len(r) else np.nan,median_ratio=r.ratio.median()))
 a.scatter(p,y,c=red,marker='|',s=340,lw=2.2,zorder=4)
 for i,row in d.iterrows():
    yy=y+(row.fold-2)*.124
    for ax,x in [(a,row.chosen),(b,row.ratio)]:
        ax.scatter(x,yy,c=(teal if row.ratio<1 else navy) if ok[i] else grey,marker='o' if ok[i] else 'x',s=21,lw=1)
a.set(yticks=range(6),yticklabels=list(names.values()),ylim=(5.58,-.58),xlabel='Selected period  (days)',xscale='log')
a.set_title('Period selected in each training fold',loc='left');a.set_xticks([10,30,100,300,1000]);a.xaxis.set_major_formatter(ScalarFormatter())
b.set(xscale='log',xlabel='Weighted prediction error ratio    •    K3 / K2')
b.set_title('Prediction on withheld Gaia visits',loc='left');b.axvline(1,c=red,lw=1.5)
for ax in [a,b]:grid(ax,'x')
a.legend(handles=[Line2D([],[],marker=m,ls='',color=c,label=l,ms=9 if m=='|' else 5) for l,m,c in [('Screen period','|',red),('Lower error','o',teal),('Higher error','o',navy),('Unconverged','x',grey)]],loc='upper left',bbox_to_anchor=(0,-.18),frameon=False,ncol=4,fontsize=9)
save('blind')
print(pd.DataFrame(rows).round(3).to_string(index=False));pd.DataFrame(rows).to_csv('results/blind_summary.csv',index=False)
