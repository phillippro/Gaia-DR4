from pathlib import Path
src=Path('disk.py').read_text().split('D=[prep')[0].replace('signal=np.zeros(m)','parts=[];signal=np.zeros(m)').replace('signal=np.maximum(signal,ii)','parts.append((t[k],j[k],ii));signal=np.maximum(signal,ii)').replace('return s,m,signal,mask','return s,m,parts,mask').replace('sec>3600','sec>post*3600')
exec(src)
K=kernel(0,42)
def calc(q,omit=set(),tail=False):
 s,m,parts,mask,F,S,ill=q; mask=mask.copy();u=np.zeros(m)
 for t,j,z in parts:
  if t in omit:mask[max(0,j-2):j+145]=False
  else:u=np.maximum(u,z)
 def filt(k):return project(fftconvolve(u,k/k.sum())[:m],mask,288)
 H=filt(K);Y=project(F,mask,288)
 if tail:
  L=np.column_stack([filt(np.exp(-np.arange(145)/l)) for l in (6,15,36)])
  H-=L@np.linalg.lstsq(L,H,rcond=None)[0]
 w=mad(Y[mask])**-2
 return np.array([H@Y,H@H])*w
def coef(r):return r[0]/r[1]
def allsum(D,o,tail):return sum(calc(q,o,tail) for q in D)
cross=[];delrow=[];ranked=[]
for post in [1,2]:
 D=[prep(f) for f in sorted(glob.glob('tess*.fits'))]
 events=sorted(sum([q[-1] for q in D],[]),key=lambda z:-z[-1])
 for tail in [False,True]:
  V=np.array([calc(q,tail=tail) for q in D]);R=V.sum(0)
  print('base',post,tail,coef(R))
  for q,v in zip(D,V):
   b=max(0,coef(R-v));loss=b*b*v[1]-2*b*v[0]
   cross.append([post,tail,q[0],coef(R-v),coef(v),v[1]/R[1],loss])
  for m in [0,1,3,5,10]:
   o=set(e[1] for e in events[:m]);r=allsum(D,o,tail)
   ranked.append([post,tail,m,coef(r),r[1]/R[1]])
  if not tail:
   for q,v in zip(D,V):
    for s,t,ed in q[-1]:
     r=R-v+calc(q,{t})
     delrow.append([post,s,t,ed,coef(r),r[1]/R[1]])
for a,l,k in [(cross,'post tail held training test share delta_loss','sector_cv'),(ranked,'post tail removed beta retained','drop_top'),(delrow,'post sector btjd ed beta retained','drop_single')]:
 b=pd.DataFrame(a,columns=l.split());b.to_csv(k+'.csv',index=False)
 if len(b)<50:print(b.round(4).to_string(index=False))
 else:
  for p,g in b.groupby('post'):print(p,g.loc[[g.beta.idxmin(),g.beta.idxmax()]],g.nlargest(3,'ed'))
groups=[]
for post in [1,2]:
 D=[prep(f) for f in sorted(glob.glob('tess*.fits'))]
 for tail in [False,True]:
  V=np.array([calc(q,tail=tail) for q in D]);R=V.sum(0)
  for q,v in zip(D,V):
   e=np.array(q[-1])
   for g in np.split(e,np.where(np.diff(e[:,1])>0.5)[0]+1):
    r=R-v+calc(q,set(g[:,1]),tail)
    groups.append([post,tail,q[0],g[0,1],g[-1,1],len(g),coef(r),r[1]/R[1]])
g=pd.DataFrame(groups,columns='post tail sector start end n beta retained'.split());g.to_csv('drop_groups.csv',index=False)
print(g.groupby(['post','tail']).beta.agg(['size','min','max','median']))
print(g.groupby(['post','tail']).n.max())
print('zero',sum(pd.read_csv('disk_flares.csv').duration_proxy_s==0))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,ax=plt.subplots(2,1,figsize=(8,4.1),sharex=True)
for a,j in zip(ax,[1,2]):
 for tail,c,lab in [(False,'#087b77','Disk only'),(True,'#d26037','Disk + stellar tails')]:
  d=g[(g.post==j)&(g['tail']==tail)]
  a.scatter(range(1,45),d.beta,c=c,s=17,label=lab)
 a.axhline(0,lw=.8,c='#25445a');a.set_ylabel(f'β  ({j} h mask)');a.spines[['top','right']].set_visible(False);a.grid(axis='y',alpha=.25)
ax[0].legend(frameon=False,ncol=2,loc='center right',fontsize=9);ax[1].set_xlabel('Omitted group in chronological order');fig.tight_layout();plt.savefig('groups.png',dpi=200,bbox_inches='tight')
