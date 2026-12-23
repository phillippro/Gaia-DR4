"""Run with the committed tables and posterior samples. All axes show model predictions or density."""
from pathlib import Path
import numpy as np, pandas as pd
from posterior import get,weight,orbit,assess
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
mpl.rcParams.update({'font.family':['DejaVu Sans','Noto Sans CJK JP'],'font.size':10,
 'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#a3b3bc','axes.labelcolor':'#234153',
 'xtick.color':'#284255','ytick.color':'#284255','text.color':'#12394c','legend.frameon':False,'axes.unicode_minus':False,
 'svg.fonttype':'path'})
teal='#007b75';navy='#153e5b';amber='#c36126'
Path("tmp").mkdir(exist_ok=True)
def draw():
 fig,axs=plt.subplots(1,2,figsize=(8.1,2.65),layout='constrained')
 for ax,col,xlim,label in zip(axs,['P','mass'],[(4,13),(4,14)],['周期（年）','质量（木星质量）']):
  for folder,mode,color,name in [('chains','free',amber,'各阶段独立零点'),('calibrated','cal',teal,'标准星校准')]:
   a=get(folder,62350,'single')
   w=weight(a,assess(62350,orbit(a),mode)-a.ln_hist.values)
   v=a.P.values if col=='P' else a.q.values*a.M1.values*1047.3486
   bins=np.arange(xlim[0],xlim[1]+.0001,.16 if col=='P' else .25)
   y,edges=np.histogram(v,bins,weights=w)
   y/=np.diff(bins)
   ax.stairs(y,bins,color=color,lw=1.55,label=name);ax.stairs(y,bins,fill=True,color=color,alpha=.11)
  ax.grid(axis='y',color='#e1eaed',lw=.6);ax.set_axisbelow(True);ax.set(xlabel=label,xlim=xlim,ylim=(0,None))
  if col=='mass':
   ax.axvline(13,color='#7b8e9b',ls='--',lw=.9)
   ax.text(12.8,ax.get_ylim()[1]*.80,'13',color='#5f7181',ha='right')
  else:
   ax.legend(loc='upper right',fontsize=9);ax.set(ylabel='后验概率密度')
 fig.savefig('tmp/density.png',dpi=200);plt.close(fig)
 pred=pd.read_csv('tables/RV_predictions.csv')
 fig,ax=plt.subplots(figsize=(8.2,3.08),layout='constrained')
 for k,c,n in [('w0',teal,'7.33 年附近'),('w1',amber,'5.81 年附近')]:
  d=pred[pred.model==k]
  ax.fill_between(d.epoch,d.delta_ms16,d.delta_ms84,color=c,alpha=.17)
  ax.plot(d.epoch,d.delta_ms50,color=c,lw=2,label=n)
  sel=d.epoch.isin([2027.25,2028.25,2029.25,2030.25])
  ax.scatter(d.epoch[sel],d.delta_ms50[sel],s=25,c=c,zorder=4,edgecolor='white',linewidth=.7)
 for t in [2027.25,2028.25,2029.25,2030.25]:ax.axvline(t,color='#afbec6',lw=.7,ls=':')
 ax.axhline(0,color='#7b8e9b',ls='--',lw=.7)
 ax.set(xlim=(2027,2031),xticks=np.arange(2027,2032),ylabel='相对视向速度（m/s）',xlabel='观测年份')
 ax.ticklabel_format(axis='x',style='plain',useOffset=False)
 ax.legend(loc='lower left',fontsize=9.5)
 fig.savefig('tmp/forecast.png',dpi=200);plt.close(fig)

if __name__=='__main__':draw()

def scans():
 df=pd.read_csv('tables/hip62350_scans.csv')
 fig,axs=plt.subplots(1,2,figsize=(8.35,3.22),layout='constrained',gridspec_kw={'width_ratios':[1,1.38]})
 for mission,ax,title in zip(['Hip','Gaia'],axs,['Hipparcos IAD','Gaia DR4']):
  d=df[df.mission==mission]
  ax.axhline(0,color='#90a8ae',lw=.7)
  ax.scatter(d.year,d.obs_sigma,c=navy,s=10,alpha=.68,label='观测')
  ax.vlines(d.year,d.prediction16,d.prediction84,color=amber,lw=1.3,alpha=.8)
  ax.scatter(d.year,d.prediction50,c=amber,s=10,marker='x',lw=.8,label='轨道拟合')
  ax.set_title(title,fontsize=10.5,loc='left')
  ax.set_xlabel('观测年份')
  ax.set_xticks([1990,1991,1992,1993] if mission=='Hip' else [2015,2016,2017,2018,2019,2020])
  ax.ticklabel_format(axis='x',style='plain',useOffset=False)
  if mission=='Hip':
   ax.set_ylabel('相对无轨道拟合的偏移（单点误差）')
   ax.set_ylim(-3.3,3.3)
  else:
   ax.legend(loc='upper left',fontsize=9.5)
   ax.set_ylim(-6.4,10.8)
   ax.annotate('2019.969',xy=(2019.969,9.29),xytext=(2018.0,8.8),arrowprops={'arrowstyle':'->','color':navy,'lw':.7},fontsize=8)
 fig.savefig('tmp/scans.png',dpi=210);plt.close(fig)
if __name__=='__main__':scans()
