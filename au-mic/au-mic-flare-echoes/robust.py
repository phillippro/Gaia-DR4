exec(open('disk.py').read().split('log=[]')[0])
out=[];rng=np.random.default_rng(3092)
for pre in [0,1]:
 for g in [0,.6]:
  k=kernel(g,42);dnum=[];den=[];Dtot=0;Cn=[];info=[];samples=[];cur=[]
  for s,m,signal,mask,F,S,ill in D:
   def filt(k):
    return project(fftconvolve(signal,k/k.sum())[:m],mask,288)
   H=filt(k);Y=project(F,mask,288);Q=H.copy()
   if pre:
    U=np.column_stack([filt(np.exp(-np.arange(145)/l)) for l in (6,15,36)])
    Q-=U@np.linalg.lstsq(U,H,rcond=None)[0]
   w=1/mad(Y[mask])**2
   N=Q@Y*w;V=Q@Q*w
   Dtot+=w*(H@H)
   def parts(a):return np.add.reduceat(a,np.arange(0,m,288))
   dnum.extend(parts(Q*Y*w));den.extend(parts(Q*H*w));info.append(V)
   samples.append([s,N/V]);cur.append([s,np.max(abs(Q))])
  I=sum(info);b=sum(dnum)/I;dnum=np.array(dnum);den=np.array(den)
  draws=rng.choice([-1.,1.],(30000,len(dnum)))@dnum/I
  cut=np.quantile(draws[:15000],.99);p=(1+sum(draws>=b))/30001
  print(pre,g,'est p cut fraction',b,p,cut,I/Dtot,samples,'max',cur)
  for a in [0,.0001,.001,.01,.1,.3,1,3,10,30]:
   power=np.mean((draws[15000:]+a*den.sum()/I)>cut);out.append([pre,g,b,p,cut,I/Dtot,a,power])
pd.DataFrame(out,columns='tail g estimate p cut retained injection power'.split()).to_csv('disk_blocks.csv',index=False)
# day block injections in real residuals for two planets, reweighted shifted echoes precomputed per event
l=pd.read_csv('refit.csv');sc=pd.read_csv('scores.csv');out=[]
for key in 'bc':
 a=sc[sc.planet==key];ids=np.unique(np.floor(a.time),return_inverse=True)[1];draws=rng.choice([-1.,1.],(30000,max(ids)+1))[:,ids];D=a['info'].sum()
 zero=draws@a.num.values/D;cut=np.quantile(zero[:15000],.99)
 for amp,grp in l[l.planet==key].groupby('amp'):
  # inject delayed replica into each of the signed event residual series; refit nuisance by linear least squares
  recovered=(draws[15000:]@a.num.values+amp*a['info'].sum())/D
  out.append([key,amp,cut,np.mean(recovered>cut),np.median(recovered)])
pd.DataFrame(out,columns='planet injected cut power median'.split()).to_csv('planet_blocks.csv',index=False)
