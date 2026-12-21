exec(open('evidence.py').read().split('out=[]')[0])
ids=np.where(a['sample']!='KPF')[0];tab=a.iloc[ids];lw=np.log(tab.wt.values)+ga[ids];lw-=logsumexp(lw)
rotations=np.arange(0,360,10);z,W,df,q0,l0=prepare()
out=[]
for seed in [2,3,4]:
 rng=np.random.default_rng(seed);ix=rng.choice(ids,11000,p=np.exp(lw));x=a.east.values[ix];y=a.north.values[ix];ff=f[ix]
 for r in rotations:
  c,s=np.cos(np.deg2rad(r)),np.sin(np.deg2rad(r));xx=x*c+y*s;yy=y*c-x*s
  lr=np.concatenate([ll(model(phase(xx[j:j+1000],yy[j:j+1000]),ff[j:j+1000]),cfg['physical']) for j in range(0,len(ix),1000)])
  out.append([seed,r,np.mean(np.exp(lr))])
 t1=pd.DataFrame(out,columns=['seed','angle','bf']);t1.to_csv('rotation.csv',index=False)
 print(seed,t1.groupby('angle').bf.mean().nlargest(4),t1.bf.mean(),flush=True)
