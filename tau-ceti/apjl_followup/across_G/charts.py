"""Vector figures for the paper and data supplement."""
from fields import *
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
plt.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':10,
'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,
'xtick.major.size':3,'ytick.major.size':3,'axes.labelsize':9,'legend.frameon':False,'axes.titlepad':7})
ink='#172f45';gold='#be520f';sea='#007672';grey='#71859a';pal='#ebf1f5';plum='#725089'
def data(key):return read('results/'+key+'.tsv')
def label(ax,t):
 ax.set_title(t,loc='left',fontweight='bold',color=ink)
 ax.grid(axis='y',color=pal,linewidth=.9);ax.set_axisbelow(True)
def group(tag,run,lo,hi):
 z=data(tag+'_rotations')
 a=z[(z.run==run)&(z.lo==lo)&(z.hi==hi)&z.center].iloc[0]
 q=data('swap_'+tag)
 b=q[(q.run==run)&q.center&(q.band.astype(str)=='all_faint' if lo==6 and hi==25 else q.lo==lo)].iloc[0]
 assert a.n==b.n and abs(a.observed-b.obs)<1e-8
 return a,b
def err(ax,x,u,l,h,c,marker='o',name=None,ms=5,open=False):
 ax.errorbar(x,u,yerr=np.array([np.array(u)-l,np.array(h)-u]).reshape(2,-1),fmt=marker,color=c,lw=1,ms=ms,capsize=2,mfc='white' if open else c,label=name,clip_on=False)
def fraction(ax,x,k,n,color,name=None,marker='o',open=False):
 ci=binomtest(int(k),int(n)).proportion_ci()
 err(ax,x,k/n,ci.low,ci.high,color,marker,name,open=open)
def pct(ax):
 ax.set_ylim(-.025,1.055);ax.set_yticks([0,.25,.5,.75,1]);ax.axhline(.5,color=grey,ls='--',lw=.9)
def graph():
 fig,aa=plt.subplots(3,2,figsize=(8.6,9.15))
 fig.subplots_adjust(left=.089,right=.978,top=.968,bottom=.064,wspace=.29,hspace=.57)
 old=data('earlier_field_stats').iloc[:13];new=data('field_stats').iloc[:10]
 labs=['<2.81','2.81–3.81','3.81–4','4–4.5','4.5–5','5–5.5','5.5–6','6–7','7–9','9–12','12–15','15–18','18+']
 a,b=aa[0]
 label(a,'a   Along-scan intercepts');label(b,'b   Positive intercepts')
 for x in [a,b]:
  x.set_xticks(range(13),labs,rotation=54,ha='right',rotation_mode='anchor');x.set_xlim(-.5,12.5)
  x.axvspan(-.5,2.5,color='#f3f5f5',zorder=-2)
 a.axhline(0,c=grey,lw=.9);pct(b)
 def tr(z):return np.arcsinh(np.asarray(z)/10)
 for t,start,color,m,name,open in [(old,-.13,grey,'s','Earlier',True),(new,3.13,sea,'o','New',False)]:
  xx=np.arange(len(t))+start
  err(a,xx,tr(t.med),tr(t.low),tr(t.high),color,m,name,ms=4,open=open)
  for i,v in enumerate(t.itertuples()):fraction(b,xx[i],v.pos,v.n,color,name if not i else None,m,open)
 ticks=[-600,-150,-40,-10,0,10,40,150,600]
 a.set_yticks(tr(ticks),[str(i).replace('-','−') for i in ticks]);a.set_ylim(tr([-1700,1000]))
 check=data('confirmation').iloc[0]
 err(a,7.36,tr(check.med),tr(check.low),tr(check.high),gold,'^','Repeat',4)
 fraction(b,7.36,check.pos,check.n,gold,marker='^')
 a.set_ylabel('Median offset (μas)');b.set_ylabel('Fraction of field stars')
 a.legend(loc='lower right',ncol=3,handletextpad=.03,columnspacing=.25,fontsize=7.4)
 for x in [a,b]:x.set_xlabel('G magnitude',labelpad=0)
 a,b=aa[1]
 label(a,'c   Sign of the projected orbit');label(b,'d   Alignment under two controls')
 bands=[('earlier','supp',0,3.81),('earlier','supp',4,5),('earlier','supp',5,6),('earlier','supp',6,25),('earlier','main',6,25),('new','main',6,25)]
 ticks=['S\n<3.81','S\n4–5','S\n5–6','S\n6+','M1\n6+','M2\n6+']
 for x in [a,b]:
  x.axvline(3.5,c=grey,lw=.6);x.set_xticks(range(6),ticks);x.set_xlim(-.55,5.55);x.set_xlabel('Processing sample and G magnitude')
 pct(a);a.set_ylabel('Fraction with C > 0');b.set_ylabel('Median |C|');b.set_ylim(0,1.04)
 for i,band in enumerate(bands):
  r,s=group(*band)
  fraction(a,i,r.pos,r.n,gold if i<4 else sea)
  a.text(i,.11,f'{int(r.pos)}/{int(r.n)}',fontsize=7.1,va='center',ha='center',color=ink)
  err(b,i-.18,r.rot_med,r.rot_lo,r.rot_hi,plum,'D','Rotated' if not i else None,4,True)
  err(b,i+.18,s.med,s.lo95,s.hi95,grey,'s','Reassigned' if not i else None,4,True)
  b.plot(i,r.observed,'o',color=ink,ms=5,label='Data' if not i else None)
 b.legend(loc='lower left',ncol=3,handletextpad=.25,columnspacing=.6,borderpad=.1)
 a,b=aa[2];label(a,'e   Direction of orbital motion');label(b,'f   Main run at 9 ≤ G < 12')
 z=data('shapes');u=z[z.center&(z.run=='supp')]
 a.plot([-1,1],[-1,1],ls='--',color=grey,lw=1)
 for sub,c,m,name in [(u[u.G>=6],sea,'o','G ≥ 6'),(u[u.G<3.81],gold,'^','G < 3.81')]:
  a.scatter(sub.sun,sub.traversal,s=20,marker=m,color=c,alpha=.85,edgecolor='white',linewidth=.35,label=name)
 a.legend(loc='upper left',handletextpad=.25);a.set_xlabel('Sine of ecliptic latitude');a.set_ylabel('−cos(inclination)');a.set_ylim(-1.07,1.07);a.set_xlim(-1.05,1.05)
 pct(b);b.set_ylabel('Fraction with positive sign')
 t=data('strength')
 for i,(sample,mode) in enumerate([('focus','C'),('broad','C'),('outside','S')]):
  r=t[(t.scope==sample)&(t['mode']==mode)&(t.band=='9')&(t.zone=='inner')].iloc[0]
  for j,(prefix,col,m,name) in enumerate([('low',gold,'o',r'$a/\sigma_a<5$'),('high',sea,'s',r'$a/\sigma_a\geq 5$')]):
   k=int(r[prefix+'_pos']);n=int(r[prefix+'_n']);loc=i+(j-.5)*.44
   fraction(b,loc,k,n,col,name if not i else None,m,False)
   b.text(loc,.226,f'{k}/{n}',color=col,fontsize=7.3,ha='center')
 b.set_xticks([0,1,2],['Targeted C','Broad C','Remaining S']);b.set_xlim(-.52,2.52);b.set_xlabel('Disjoint samples at 350–380 days');b.legend(loc='lower center',ncol=2,handletextpad=.1,borderpad=.05)
 fig.savefig('paper/figures/range.pdf',metadata={'CreationDate':None});plt.close(fig)
def prediction():
 fig,ax=plt.subplots(1,2,figsize=(8.6,3.2))
 fig.subplots_adjust(left=.09,right=.98,bottom=.25,top=.89,wspace=.29)
 a,b=ax
 label(a,'a   Fitted circular motion');label(b,'b   Withheld time groups')
 m=data('motion_summary');f=data('forecast_summary')
 for x in ax:
  x.axhline(0,c=grey,lw=.8)
  x.set_xticks(range(10),['4–4.5','4.5–5','5–5.5','5.5–6','6–7','7–9','9–12','12–15','15–18','18+'],rotation=45,ha='right',rotation_mode='anchor')
  x.set_ylabel('Median RMS reduction (μas)');x.set_xlabel('G magnitude');x.set_xlim(-.6,9.6)
  x.set_yscale('function',functions=(np.arcsinh,np.sinh))
  x.set_yticks([-40,-10,-2,0,2,10,40])
 for j,(p,c,mk) in enumerate([(250,grey,'s'),(365.25,sea,'o'),(385.2,gold,'^'),(480,plum,'D')]):
  t=m[m.period==p].iloc[:10]
  err(a,np.arange(10)+.20*(j-1.5),t.med,t.low,t.high,c,mk,f'{p} d',3.3)
 for j,(k,name,c) in enumerate([('','Earlier stars',sea),('own_','Fitted per star',gold)]):
  t=f.iloc[:10]
  err(b,np.arange(10)+.26*(j-.5),t[k+'med'],t[k+'low'],t[k+'high'],c,'o' if not j else 's',name,4.5)
 for x in ax:
  x.set_ylim(-65,150);x.legend(ncol=2,loc='upper right',handletextpad=.15,columnspacing=.55,fontsize=7.5)
 fig.savefig('paper/figures/test.pdf',metadata={'CreationDate':None});plt.close(fig)
if __name__=='__main__':graph();prediction()
