"""Figures for the HIP 62350 follow-up, built only from archived results."""
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from summarize import sample,weight
from scipy.ndimage import gaussian_filter1d
plt.rcParams.update({'font.family':['DejaVu Sans','Noto Sans CJK JP'],'font.size':9.7,
 'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#aec3cc',
 'axes.labelcolor':'#244355','xtick.color':'#254255','ytick.color':'#254255',
 'text.color':'#12394c','legend.frameon':False,'axes.unicode_minus':False})
teal='#007b72';navy='#143f60';orange='#bc5a24';grey='#697986'
def panel(ax):
 ax.grid(axis='y',color='#e0e9ed',lw=.65);ax.set_axisbelow(True)
def save(fig,name):
 fig.savefig(f'tmp/{name}.png',dpi=210);plt.close(fig)
def draw():
 Path('tmp').mkdir(exist_ok=True)
 fig,axes=plt.subplots(1,2,figsize=(8.4,2.75),layout='constrained')
 for ax,key,low,high,bins,label in zip(axes,['P','mass'],[4.5,4.5],[13.5,12.5],[90,72],['周期（年）','暗伴星质量（木星质量）']):
  panel(ax)
  for d,k,c,n in [('sky','free',navy,'仅天测'),('noE','single',teal,'保留其余 RV')]:
   a=sample(d,k);v=a.P.values if key=='P' else a.M1.values*a.q.values*1047.3486
   y,e=np.histogram(v,np.linspace(low,high,bins+1),weights=weight(a))
   y=gaussian_filter1d(y/(e[1]-e[0]),1.05)
   x=(e[1:]+e[:-1])/2
   ax.plot(x,y,lw=1.6,c=c,label=n);ax.fill_between(x,y,color=c,alpha=.08)
  ax.set(xlim=(low,high),ylim=(0,None),xlabel=label)
  if key=='P':
   ax.set_ylabel('边缘概率密度')
   for p in [5.81374,7.331125]:ax.axvline(p,c=orange,lw=.85,ls=':')
  else:ax.legend(loc='upper right',fontsize=8.5)
 save(fig,'period')
 fig,axes=plt.subplots(1,2,figsize=(8.4,2.72),layout='constrained',sharey=True)
 a=pd.read_csv('tables/forecast.csv')
 for ax,d,title in zip(axes,['sky','noE'],['仅以天测为条件','另保留非 ELODIE 的 RV']):
  panel(ax)
  for k,c,lab in [('w7',teal,'7.33 年附近'),('w5',orange,'5.81 年附近')]:
   y=a[(a.data==d)&(a.model==k)]
   ax.fill_between(y.epoch,y.dv16,y.dv84,color=c,alpha=.2)
   ax.plot(y.epoch,y.dv50,color=c,lw=1.7,label=lab)
  ax.set(xticks=[2027,2027.5,2028,2028.5,2029],xticklabels=['2027','年中','2028','年中','2029'],xlim=(2027,2029),ylim=(-104,104))
  ax.set_title(title,fontsize=10,loc='left',color=navy)
 axes[0].set_ylabel('相对视向速度（m/s）')
 axes[0].legend(loc='upper left',fontsize=8.5)
 save(fig,'rv')
 a=pd.read_csv('tables/validation.csv')
 a=a[(a.scheme=='span')&(a.instr==3)&(a.red==0)]
 fig,axes=plt.subplots(1,2,figsize=(8.4,2.9),layout='constrained',sharey=True)
 for ax,key,title in zip(axes,['top1','correct'],['正确模型排名第一','正确模型对另两者均达到 10∶1']):
  panel(ax)
  ax.axhline(90,color=grey,ls='--',lw=1)
  for k,c,lab in [('w7',teal,'7.33 年'),('w5',orange,'5.81 年'),('double',navy,'双伴星')]:
   x=a[a.truth==k]
   ax.plot(x.n,x[key]*100,'o-',color=c,ms=3.1,lw=1.5,label=lab)
  ax.set_xscale('log',base=2)
  ax.set(xlim=(1.9,101),xticks=[2,4,8,16,32,64,96],xticklabels=['2','4','8','16','32','64','96'],ylim=(-3,102),xlabel='独立观测夜数')
  ax.set_title(title,fontsize=10,loc='left')
 axes[0].set_ylabel('模拟成功率（%）')
 axes[1].legend(loc='upper left',fontsize=8.5)
 save(fig,'classify')
 d=pd.read_csv('tables/trend.csv')
 fig,ax=plt.subplots(figsize=(8.3,2.54),layout='constrained')
 panel(ax)
 for k,c,n in [('w7',teal,'7.33 年附近'),('w5',orange,'5.81 年附近'),('double',navy,'双伴星')]:
  y=d[(d.scheme=='edges')&(d.truth==k)&(d.instr==3)]
  ax.plot(y.n,y.prob*100,color=c,lw=1.9,label=n)
 ax.axhline(90,color=grey,lw=1,ls='--')
 ax.scatter([7],[90.445],s=33,c=teal,edgecolor='white',zorder=4)
 ax.annotate('7 夜',xy=(7,90.45),xytext=(5.3,97),c=teal,arrowprops={'arrowstyle':'-','lw':.7,'color':teal})
 ax.set(xlim=(1.9,96),ylim=(46,101),ylabel='检出趋势的概率（%）',xlabel='首尾集中采样的夜数')
 ax.set_xscale('log',base=2);ax.set_xticks([2,4,8,16,32,64,96],['2','4','8','16','32','64','96'])
 ax.legend(loc='lower right',fontsize=8.3,ncol=3)
 save(fig,'trend')
if __name__=='__main__':draw()
