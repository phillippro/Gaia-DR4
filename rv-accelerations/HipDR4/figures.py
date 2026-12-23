from pathlib import Path
import joint as j
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from export import data,dv
fontfile='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc'
if Path(fontfile).exists():
 font_manager.fontManager.addfont(fontfile)
 plt.rcParams['font.family']=['DejaVu Sans',font_manager.FontProperties(fname=fontfile).get_name()]
ink='#15344a';teal='#007e78';orange='#bf5723';grid='#d6e2e3';blue='#27669b'
plt.rcParams.update({'axes.edgecolor':grid,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':ink,'text.color':ink,'xtick.color':ink,'ytick.color':ink,'axes.linewidth':.75,'xtick.labelsize':9,'ytick.labelsize':9,'font.size':10,'axes.labelsize':10,'pdf.fonttype':42,'axes.unicode_minus':False})
def draw():
 z,d=data();a=z[z.strict]
 out=Path('figures');out.mkdir(exist_ok=True)
 f,ax=plt.subplots(1,2,figsize=(8.15,2.55),gridspec_kw=dict(width_ratios=[1.15,1]))
 bins=np.array([5,7.5,10,12.5,15,20,25,30,40,50.00001])
 labs=['5–7.5','7.5–10','10–12.5','12.5–15','15–20','20–25','25–30','30–40','40–50']
 x=np.arange(len(labs));c=np.histogram(a.P,bins=bins)[0];b=np.histogram(a[a.no_kepler].P,bins=bins)[0]
 ax[0].bar(x,c,color='#bdd6ed',width=.73,label='已收录')
 ax[0].bar(x,b,color=teal,width=.73,label='双表遗漏')
 for xx,yy in enumerate(c):ax[0].text(xx,yy+c.max()*.03,str(yy),ha='center',fontsize=9)
 ax[0].set(ylim=(0,c.max()*1.26),ylabel='严格解数量',xticks=x,xticklabels=labs,xlabel='周期（年）')
 plt.setp(ax[0].get_xticklabels(),ha='right',rotation=35,rotation_mode='anchor')
 ax[0].legend(fontsize=8,frameon=False,loc='upper right')
 ax[1].scatter(a.P,a.Mdark,s=10,c=teal,alpha=.7,linewidth=0,label='严格解')
 b1=d[d.watch]
 ax[1].scatter(b1.P,b1.Mdark,edgecolor=orange,facecolor='white',linewidth=1,marker='D',s=22,label='待验证')
 for n in (13,80):
  ax[1].axhline(n,ls='--',color='#adbfc2',lw=.9,zorder=0)
 ax[1].set(xlim=(4,51),yscale='log',xlabel='周期（年）',ylabel='暗伴星质量估计（木星质量）')
 ax[1].set_yticks([3,13,80,300,1000,3000],['3','13','80','300','1,000','3,000'])
 ax[1].legend(frameon=False,loc='upper right',fontsize=8)
 for g in ax:g.grid(axis='y',color=grid,lw=.5,alpha=.6);g.set_axisbelow(True);g.tick_params(length=2.5)
 f.subplots_adjust(left=.074,right=.99,bottom=.32,top=.96,wspace=.43)
 f.savefig(out/'periods.png',dpi=260);plt.close(f)
 j.load();aa=j.read_al()
 pr=pd.read_parquet('results/profiles.parquet')
 for hip,dark in [(66586,False),(62350,True),(30729,True)]:
  r=d if dark else z
  row=r[r.hip==hip].reset_index()
  if not len(row):continue
  b=next(row.itertuples());i=b.source_id;pars=j.topars(b)
  fit,A,y,inv,r,ng,na,ir,rt,W,x=j.setup(i,aa[i],dark=dark)
  res=fit.deriv(pars)[:,0]
  m=j.orb(pars,A,W)
  t=A[ir,0];err=1/A[ir,3];v=(m[ir]-res[ir])*err
  tt=np.linspace(t.min()-.3,t.max()+.3,420)
  pred=dv(*[np.array([u]) for u in [b.P,b.e,b.omega,b.M0,b.K]],tt)[:,0]
  pp=pr[(pr.source_id==i)&pr.model.eq('dark' if dark else 'free')].sort_values('P')
  f,ax=plt.subplots(1,2,figsize=(8.15,2.04),gridspec_kw=dict(width_ratios=[1.04,1]))
  col=orange if dark else teal
  ax[0].plot(tt+2017.5,pred,color=col,lw=1.8,zorder=2)
  for k,label in [(True,'Gaia'),(False,'地面')]:
   rv=j.rad[i];rv=rv[rv[:,4]==1];use=(rv[:,3]==0)==k
   if use.sum():ax[0].errorbar(t[use]+2017.5,v[use],yerr=err[use],marker='o' if k else 's',ls='none',mfc='white',mec=ink if k else orange,ecolor='#7b94a0',ms=3.2,lw=.7,mew=.8,label=label)
  ax[0].set(xlabel='观测年份',ylabel='相对 RV（km/s）')
  ax[0].ticklabel_format(useOffset=False,axis='x')
  ax[0].legend(loc='best',ncol=2,fontsize=7,frameon=False)
  a2=ax[1];a2.set_xscale('log')
  a2.plot(pp.P,np.minimum(pp.dchi,35),marker='.',ls='-',color=col,ms=3,lw=1.1)
  a2.axhline(9,linestyle='--',color='#8b9fa7',linewidth=1.)
  a2.axvline(b.P,color=ink,ls=':',lw=1.1)
  a2.scatter([b.P],[0],s=26,color=ink,zorder=3)
  a2.set(xlim=(1.75,103),ylim=(-1.5,37),xlabel='试探周期（年）',ylabel='缩放后 Δχ²')
  a2.set_xticks([2,5,10,20,50,100],['2','5','10','20','50','100'])
  for g in ax:g.grid(axis='y',color=grid,lw=.5);g.set_axisbelow(True);g.tick_params(length=2.2)
  f.subplots_adjust(left=.082,right=.98,bottom=.26,top=.965,wspace=.37);f.savefig(out/f'HIP{hip}.png',dpi=260);plt.close(f)
if __name__=='__main__':draw()
