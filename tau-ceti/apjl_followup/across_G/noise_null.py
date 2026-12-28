"""Fixed-element, unselected Gaussian benchmark for projected orbital shapes."""
from focus import get,read,save,sky,np,pd,residual,sys
def simulate(x,r,rng,n):
 H=x[sky].values
 m=(x.year_offset.values*365.25-r.t_periastron)*2*np.pi/r.period
 e=r.eccentricity
 E=m+.85*e*np.sign(np.sin(m))
 for _ in range(30):E-=(E-e*np.sin(E)-m)/(1-e*np.cos(E))
 assert np.max(abs(E-e*np.sin(E)-m))<1e-10
 T=np.c_[H[:,:2]*(np.cos(E)-e)[:,None],H[:,:2]*(np.sqrt(1-e*e)*np.sin(E))[:,None]]
 V=residual(H,T)
 d=residual(H,-np.ones(len(x)))
 Q,R=np.linalg.qr(V,mode='reduced')
 assert np.linalg.matrix_rank(R)==4
 # the projected Gaussian AL error has four independent coordinates here.
 z=rng.standard_normal((4,n))
 obs=np.array([r.b_thiele_innes,r.a_thiele_innes,r.g_thiele_innes,r.f_thiele_innes])
 z=np.column_stack([R@obs,z])
 C=((d/np.linalg.norm(d))@Q@z)/np.linalg.norm(z,axis=0)
 B,A,G,F=np.linalg.inv(R)@z
 det=B*F-A*G
 b2=(B*B+A*A+G*G+F*F)/2
 turn=det/(b2+np.sqrt(np.maximum(0,b2*b2-det*det)))
 assert abs(turn[0]-(obs[0]*obs[3]-obs[1]*obs[2])/r.semi_major_axis**2)<1e-8
 return C,turn,np.linalg.cond(R)
def analyze(label,n=3999):
 c,v=get(label)
 obs=read('results/'+label+'_orbits.tsv')
 c=c.drop(columns="C",errors="ignore").merge(obs[['source_id','C']],on='source_id',validate='1:1')
 lookup=dict(list((sid,x) for sid,x in v.groupby('source_id')))
 rng=np.random.default_rng(504+['earlier','new','focus'].index(label))
 C,Y,condition=map(np.asarray,zip(*(simulate(lookup[r.source_id],r,rng,n) for r in c.itertuples())))
 np.testing.assert_allclose(c.C,C[:,0],atol=1e-7)
 solar=np.sin(np.radians(c.ecl_lat.values))[:,None]
 mismatch=abs(Y-solar)
 same=Y*solar>0
 save(dict(source_id=c.source_id,G=c.G,period=c.period,run=c.run,central=c.center,C=C[:,0],condition=condition,
  traversal=Y[:,0],sun=solar[:,0],mismatch=mismatch[:,0],absC_noise=np.median(abs(C[:,1:]),axis=1),
  mismatch_noise=np.median(mismatch[:,1:],axis=1),same_noise=same[:,1:].mean(1)),'noise_sources_'+label)
 out=[]
 for run in ('main','supp'):
  for l,h in [(0,3.81),(4,5),(5,6),(6,25),(6,9),(9,12),(12,15),(15,18),(18,25)]:
   for period,keep in [('center',c.center),('other',~c.center),('near',(c.period>=350)&(c.period<380))]:
    if period=='near' and label=='focus':continue
    idx=(c.run==run)&(c.G>=l)&(c.G<h)&keep
    if idx.sum()<4:continue
    outrow=dict(label=label,run=run,lo=l,hi=h,period=period,n=int(idx.sum()))
    for key,stat,sign in [('absC',np.median(abs(C[idx]),axis=0),1),('err',np.median(mismatch[idx],axis=0),-1),('agree',same[idx].mean(0),1)]:
     lo,med,hi=np.percentile(stat[1:],[2.5,50,97.5])
     outrow.update({key:stat[0],key+'_low':lo,key+'_ref':med,key+'_high':hi,key+'_tail':(1+(sign*stat[1:]>=sign*stat[0]).sum())/(n+1)})
    out.append(outrow)
 save(out,'noise_'+label)
 t=pd.DataFrame(out)
 print(t[(t.period=='center')&((t.lo<6)|(t.hi==25)|(t.lo==9))].round(4).to_string(index=False))
if __name__=='__main__':
 for name in (sys.argv[1:] or ['earlier','new','focus']):analyze(name)
