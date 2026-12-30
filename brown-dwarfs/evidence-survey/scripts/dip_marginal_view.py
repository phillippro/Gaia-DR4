"""Diagnostics that count each reused image state once."""
from pair_views import *
import numpy as np
def process(full=True):
    old=group(read('results/dip_astrometry.csv'),'component primary mass mode rho form')
    out=[];complete=[]
    for src,nrep in [('marTrial',1),('marBound',8)]:
        raw=rows(src,'field')
        if not raw and not full:continue
        assert len(raw)==4*nrep*48
        bound(raw,'error',1.e-5);bound(raw,'verify',1.e-5)
        for v in raw:
            assert int(v['N'])==8192 and int(v['countA'])==(128 if src=='marBound'else 16)
            assert int(v['countB'])==(8 if src=='marBound'else 2)
            assert max(abs(float(v[k])-u)for k,u in zip(('mean','mass1','freq'),(1.,.5,.5)))<5.e-4
        for lab,g in labels(raw,'tag component primary mass mode e rho'):
            assert nrep==len({x['seed']for x in g})==len(g)==len({x['rep']for x in g})
            a=lab['component'];b=lab['primary']
            t,=old[a,b,lab['mass'],lab['mode'],lab['rho'],'independent']
            v=dict(**lab,states=sum(floats(g,'N')),countA=g[0]['countA'],countB=g[0]['countB'],
                used=sum(floats(g,'used')),prior=sum(floats(g,'prior')),reps=nrep)
            for k in ('null','A','both','B'):
                x=np.array(floats(g,k))+np.log(floats(g,'prior'))
                w=np.exp(x-lse(x))
                for u in ('','_a','_b'):
                    v[k+'_ess'+u]=1./sum(w*w/floats(g,k+'_ess'+u))
                    v[k+'_peak'+u]=max(w*floats(g,k+'_peak'+u))
                if k=='A':
                    v['proposal_ess']=1./sum(w*w/floats(g,'orbit_ess'))
                    v['proposal_peak']=max(w*floats(g,'orbit_peak'))
            v['min_ess']=min(f for k,f in v.items()if '_ess'in k and k!='proposal_ess')
            v['peak']=max(f for k,f in v.items()if '_peak'in k and k!='proposal_peak')
            for k,j,h in [('B','null','B0'),('A','null','A0'),('both','A','bothA'),
                          ('halfboth','halfA','checkA'),('halfB','A','checkB')]:
                contrast(v,g,k,j,h,'prior')
            for k in ('A0','B0','bothA'):v['old_'+k]=t['BF_'+k]
            v['old_ess']=t['min_ess']
            v['old_peak']=t['max_share']
            v['shift']=v['ln_bothA']-float(t['ln_bothA'])
            v['half_change']=max(abs(v['ln_bothA']-v['ln_'+q])for q in ('checkA','checkB'))
            v['flag']=int(nrep<8 or v['min_ess']<800 or v['peak']>.025)
            qmid(v,g,'amp K axis scale')
            out.append(v)
    summary('dip_marginal',out)
    for label,g in labels([r for r in out if r['tag']=='marBound'],'mode mass rho'):
        assert len(g)==4
        d=dict(**label,flag=sum(v['flag']for v in g))
        for k in ('min_ess','peak','BF_A0','BF_B0','BF_bothA','se_bothA','half_change','amp50','K50','axis50'):
            d[k+'_lo']=min(floats(g,k));d[k+'_hi']=max(floats(g,k))
        complete.append(d)
    if complete:
        summary('dip_marginal_ranges',complete)
        print('flagged',sum(r['flag']for r in complete))
if __name__=='__main__':process('--trial'not in sys.argv)
