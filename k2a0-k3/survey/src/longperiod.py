"""Adjudicate long-period residuals by refitting K2 with an extra trend and profiling period."""
from model import *
from pathlib import Path
import os,json,time
from driver import stringify
from multiprocessing import Pool
x=pd.read_csv('input/sample.csv')
side=int(os.environ['SIDE'])
stars={r.source_id:r for r in x[x.side==side].itertuples()}
visits=dict(list(pd.concat([pd.read_pickle('work/'+s+'.pkl') for s in ['pilot','survey']]).groupby('source_id')))
def profile(sid):
 a=json.loads(Path('work/al/'+str(sid)+'.json').read_text())
 p=Path('work/retry/'+str(sid)+'.json')
 if p.exists():a=json.loads(p.read_text()).get('al',a)
 if not (a['bestP']>=1200 and a['bic']>15):return []
 r=stars[sid];v=visits[sid]
 rows=[]
 for mode in ['control','free']:
    m=Model(r,v,mode=mode)
    b=m.fit(np.array(a['k2_z']),maxeval=600)
    for order in (2,3):
        tr=Model(r,v,mode=mode)
        tr.base=np.column_stack([tr.base]+[(tr.t/365.25)**k*d for k in range(2,order+1) for d in (tr.s,tr.c)])
        d=tr.fit(b.z,maxeval=600)
        rows.append(dict(source_id=str(sid),model='degree'+str(order),mode=mode,bic=m.n*np.log(b.rss/d.rss)-2*(order-1)*np.log(m.n),ok=b.ok and d.ok))
    for P in [1050,1200,1400,1500,1650,1800,2000,2200,2400,2700,3000,3400,4000,5000,6000,8000,12000]:
        def pack(z):return np.r_[z[:6],m.span/P,z[6:]]
        def fun(z):return solve(m.design(pack(z)),m.y)[0]
        best=None
        for e0,phase in [(a['e3'],a['phase3']),(.45,a['phase3']),(.65,a['phase3']+.5)]:
            opt=least_squares(fun,np.r_[b.z,e0,phase],bounds=(np.r_[m.lo,0.,phase-.56],np.r_[m.hi,.97,phase+.56]),max_nfev=440,x_scale='jac',ftol=2e-7,xtol=2e-7)
            if best is None or opt.cost<best.cost:best=opt
        D=m.design(pack(best.x));res,beta,rank,cond=solve(D,m.y)
        rows.append(dict(source_id=str(sid),model='orbit',mode=mode,period=P,e=best.x[6],amp=np.linalg.svd(beta[-4:].reshape(2,2),compute_uv=False)[0],
                         bic=m.n*np.log(b.rss/(res@res))-7*np.log(m.n),ok=b.ok and best.success))
 print(sid,len(rows),time.ctime())
 return rows
if __name__=='__main__':
 with Pool(int(os.environ['SLURM_CPUS_PER_TASK'])) as pool:
    q=[r for sub in pool.map(profile,list(stars),chunksize=4) for r in sub]
 pd.DataFrame(q,columns=['source_id','model','mode','period','e','amp','bic','ok']).to_csv('output/long%d.csv'%side,index=False)
 print('Long profiles',len(q))
