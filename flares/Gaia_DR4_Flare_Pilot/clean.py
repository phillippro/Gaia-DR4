exec(open('analyze.py').read().split('out=[]')[0])
from scipy.stats import false_discovery_control
D=pd.read_csv('transits.csv',dtype={'source_id':str,'tid':str});D=D[(D.used==D.n)&(D.blend==0)&(D.multi==0)].copy()
out=[]
for s,g in D.groupby('source_id'):
 q=g.quiet.values;y=g.w.values;u=np.deg2rad(g.theta.values);T=(g.t.values-2700)/365.25
 X=np.c_[np.sin(u),np.cos(u)];X5=np.c_[X,T[:,None]*X,g.P.values];X7=np.c_[X5,T[:,None]**2*X]
 if q.sum()<20 or not g.flare.any():continue
 for k,xx in [('5',X5),('7',X7)]:
  r=resid(xx,y,q);g['r'+k]=r;g['Z'+k]=(r-np.median(r[q]))/mad(r[q]);g['p'+k]=[(1+sum(abs(r[q])>=abs(rr)))/(1+q.sum()) for rr in r]
 out.append(g)
d=pd.concat(out);d.to_csv('strict.csv',index=False)
ev=d[d.flare].copy();q=d[d.quiet]
exec(open('stats.py').read().split('q=d[d.quiet]')[1].replace('ranked.csv','strict_ranked.csv').replace('summary.csv','strict_summary.csv'))
