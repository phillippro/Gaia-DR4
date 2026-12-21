exec(open('fit.py').read().split('for idx,s in')[0])
refs=['14_'+v for v in '0044 0137 0984 3194 3663 3891'.split()]
tgt='14_0002';sub=t[t.key==tgt];rot=sub.rot.mean();T=model(R,P,rot)
obs={k:C[t.key==k,0]@Q for k in refs+[tgt]}
rows=[]
for k in refs:
 rr=[v for v in refs if v!=k];means=np.array([obs[v].mean(0) for v in rr]);m=means.mean(0)
 cov=.5*(np.cov(means.T)+np.mean([np.cov(obs[v].T)/len(obs[v]) for v in rr],0))
 W=np.linalg.inv(.35*cov+.65*np.eye(28)*np.trace(cov)/28)
 H=T@W;H/=np.sum(H*T,1)[:,None];ft=H@(obs[tgt].mean(0)-m)
 print(k,ft.max()*100,R[ft.argmax()],P[ft.argmax()],ft[(R==84)&(P==238)]*100,flush=True)
 for rd,ang in [(74,250),(84,238)]:
  th=np.radians(ang-rot);ix=np.flatnonzero((R==rd)&(P==ang))[0]
  imgs=[]
  for row in t[t.key==k].itertuples():
   a,r,_,_=image(row.file);b=shift(a,[rd*np.cos(th)/9.952,-rd*np.sin(th)/9.952],order=3)
   imgs.append([measure(a+f*b,r)[0]@Q for f in [0,.008,.012,.02]])
  for f,v in zip([0,.008,.012,.02],np.mean(imgs,0)):
   z=H@(v-m);j=z.argmax();dist=np.hypot(rd-R[j],2*np.sqrt(rd*R[j])*np.sin(np.deg2rad(P[j]-ang)/2))
   rows.append([k,rd,ang,f,z[ix],R[j],P[j],z[j],dist,ft[ix]])
d=pd.DataFrame(rows,columns='control rho pa flux fit_at_position best_rho best_pa best_flux offset_mas target_without_control'.split())
d.to_csv('blind.csv',index=False)
print(d.assign(near=d.offset_mas<10).groupby(['rho','flux']).near.sum())
