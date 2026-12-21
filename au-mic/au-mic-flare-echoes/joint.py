from flare import *
import matplotlib.pyplot as plt
exec(open('disk.py').read().split('def kernel')[1].split('D=[prep')[0].replace('(g,rout):','def kernel(g,rout):').replace('/300','/5'))
s,dt,t,F,S,tr,y,n,L=load(glob.glob('tess2025*fits')[0])
p=pd.read_csv('phot.csv');t0=3885.5543664526194
def curves(ap='b',ref='1',sap=False):
 out={}
 x=(t-t0)*1440;k=(x>-35)&(x<60)
 a=(S if sap else F)[k];x=x[k];a=a/np.median(a[x<-5])-1
 out['TESS']=(x,a,n)
 for c in ['fa14','fa01','fa06']:
  d=p[p.camera==c];x=d['min'].values;a=(d['0'+ap]/d[ref+ap]).values
  a=a/np.median(a[x<-3.5])-1
  out[c]=(x,a,0.012)
 return out
C=curves()
for c,(x,a,e) in C.items():
 k=(x>-3)&(x<2);j=(x>5)&(x<9)
 if k.any():print(c,'peak',a[k].max(),x[k][a[k].argmax()],'second',a[j].max(),x[j][a[j].argmax()])
def build(C,g=0,cut=11,deg=1):
 grid=np.arange(-120,1000)/12
 K=kernel(g,42);out={}
 for c in ['TESS','fa01']:
  x,a,e=C[c]
  if c=='TESS':u,v=x,a
  else:
   u,v=np.hstack([C[z][:2] for z in ['fa01','fa14']]);ix=u.argsort();u,v=u[ix],v[ix]
  pulse=np.maximum(np.interp(grid,u,v),0)*((grid>=-3.5)&(grid<cut))
  H=np.convolve(pulse,K)[:len(grid)]
  q=(x<-3.5)|((x>=cut)&(x<=(60 if c=='TESS' else 25)))
  X=x[q];h=np.interp(X,grid,H)
  out[c]=(X,a[q],e,h,np.vander(X/60,deg+1))
 return out
def comps(data,tau):
 x,a,e,h,B=data
 tail=np.exp(-np.maximum(x-11,0)/tau)*(x>0)
 A=np.column_stack([B,tail]);y=np.column_stack([a,h]);r=(y-A@np.linalg.lstsq(A,y,rcond=None)[0])/e
 return (r[:,0]@r[:,0],r[:,0]@r[:,1],r[:,1]@r[:,1])
def run(D,mode='same'):
 taus=np.arange(2,60.1,.25)
 M,N=[np.array([comps(v,z) for z in taus]) for v in D.values()]
 if mode=='T':P=M
 elif mode=='free':P=(M[:,None,:]+N[None,:,:]).reshape(-1,3)
 else:P=M+N
 a,b,c=P.T;score=a-b*b/c;i=score.argmin();beta=b[i]/c[i];sel=score<=score[i]+1
 w=np.sqrt(np.maximum(0,1+score[i]-score[sel])/c[sel]);mid=b[sel]/c[sel]
 z=taus[i//len(taus) if mode=='free' else i];u=taus[i%len(taus)]
 return dict(mode=mode,tauT=z,tauU=u if mode!='T' else np.nan,beta=beta,lo=min(mid-w),hi=max(mid+w),chi=score[i],delta=a.min()-score[i],N=sum(len(v[0]) for v in D.values()) if mode!='T' else len(D['TESS'][0]))
rows=[]
for name,C1,g,cut,deg in [('base',C,0,11,1),('forward',C,.6,11,1),('late',C,0,14,1),('quad',C,0,11,2),('sap',curves(sap=True),0,11,1),('ap27',curves('a'),0,11,1),('ap40',curves('c'),0,11,1),('ref2',curves(ref='2'),0,11,1)]:
 for m in ['T','same','free']:
  D=build(C1,g,cut,deg);rows.append(dict(test=name,**run(D,m)))
R=pd.DataFrame(rows);R.to_csv('joint.csv',index=False);print(R.iloc[:9].round(3).to_string(index=False));print(R.query("mode=='same'").iloc[3:].round(3).to_string(index=False))
plt.rcParams.update({'font.size':10,'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#a6bbc3','axes.labelcolor':'#16344a'})
D=build(C);col=['#124565','#00877e','#c26334','#7a7193']
fig,axs=plt.subplots(2,1,figsize=(8,4.4),sharex=True,layout='constrained')
for j,(c,(x,a,e)) in enumerate(C.items()):
 ax=axs[int(j>0)];q=(x>-23)&(x<58)
 ax.plot(x[q],a[q]*100,'.',ms=4 if not j else 6,color=col[j],label=c if not j else 'U / '+c)
 if c in D:
  X,y1,e,h,B=D[c];A=np.c_[B,np.exp(-np.maximum(X-11,0)/15.75)*(X>0)]
  pred=A@np.linalg.lstsq(A,y1,rcond=None)[0]
  for mask in [X<0,X>0]:ax.plot(X[mask],pred[mask]*100,color='#d04f30',lw=1.6)
for ax in axs:
 ax.set_xlim(-22,55);ax.axvspan(-3.5,11,color='#eee6d2',alpha=.6);ax.legend(ncol=3,frameon=False,loc='upper right');ax.set_ylabel('Excess (%)')
axs[1].set_xlabel('Minutes from TESS peak  |  BTJD 3885.554366');fig.savefig('joint.png',dpi=190)
fig,ax=plt.subplots(figsize=(8,3.15),layout='constrained')
for j,((_,r),name) in enumerate(zip(R.iloc[[0,1,2,4,5,10,13,22]].iterrows(),['TESS only','TESS + U, shared decay','TESS + U, free decay','HG 0.6, shared','HG 0.6, free','Quadratic trend, shared','SAP, shared','Reference 2, shared'])):
 ax.errorbar(r.beta,7-j,xerr=[[r.beta-r.lo],[r.hi-r.beta]],fmt='o',capsize=3,color=col[1 if j==1 else 0]);ax.text(-4.6,7-j,name,va='center',ha='right')
ax.axvline(0,color='#c26334',ls='--');ax.set_xlim(-8.7,2.55);ax.set_xticks(range(-4,3));ax.set_yticks([]);ax.spines['left'].set_visible(False);ax.set_xlabel('Signed echo coefficient  /  profile intervals at Δχ² = 1');fig.savefig('profile.png',dpi=190)
# Synthetic power at fixed measured driver, reprofiling shared decay
rng=np.random.default_rng(2812)
taus=np.arange(2,60.1,.25);blocks=[];H=[];sim=[]
for c,(x,a,e,h,B) in D.items():
 tails=np.exp(-np.maximum(x-11,0)[None,:]/taus[:,None])*(x>0)
 Q=np.linalg.qr(B)[0];P=np.eye(len(x))-Q@Q.T;V=tails@P;V/=np.linalg.norm(V,axis=1)[:,None]
 v=V[55];model=Q@(Q.T@a)+v*(v@a);res=a-model
 if c=='TESS':
  noise=np.hstack([np.concatenate([np.roll(rr,-rng.integers(len(rr)))[:min(9,len(rr))] for _ in range((len(rr)+8)//9)])[:len(rr)] for rr in [res[x<0],res[x>0]]])
  noise=np.column_stack([np.concatenate([rr[(rng.integers(len(rr),size=((len(rr)+8)//9,1))+np.arange(9)) .ravel()[:len(rr)]%len(rr)] for rr in [res[x<0],res[x>0]]]) for _ in range(3000)])
 else:noise=rng.normal(0,e,(len(a),3000))
 sim.append((P@(model[:,None]+noise))/e);H.append(P@h/e);blocks.append(V)
def power(m):
 A=B=G=0
 for Y,h,V in list(zip(sim,H,blocks))[:m]:
  z=V@Y;v=(V@h)[:,None];A=A+(Y**2).sum(0)-z*z;B=B+h@Y-v*z;G=G+h@h-v*v
 def estimate(u):
  i=np.argmin(A+2*u*B+u*u*G-(B+u*G)**2/G,axis=0)
  return (B/G)[i,np.arange(len(i))]+u
 null=estimate(0);thr=np.quantile(null[:1500],.99)
 for u in [0,.001,.01,.1,1,3,6,10]:
  print('power',m,round(thr,4),u,np.mean(estimate(u)[1500:]>thr))
power(1);power(2)
fig,axes=plt.subplots(1,2,figsize=(8,2.7),layout='constrained')
for j,c in enumerate(['fa01','fa06','TESS']):
 if j==2:x=(t-t0)*1440;a=F
 else:x,a,e=C[c];a=a+1
 m=(x>56)&(x<86);r=a/np.median(a[(x>58)&(x<67.6)])-1
 ax=axes[int(j==2)];ax.plot(x[m],r[m]*100,'.-',ms=5 if j<2 else 3,lw=.8,label=c,color=col[[1,2,0][j]])
 print('late peak',c,100*max(r[m]),x[m][np.argmax(r[m])])
 ax.set_xlabel('Minutes from main peak');ax.set_ylabel('Local excess (%)');ax.legend(frameon=False)
fig.savefig('late.png',dpi=200)
