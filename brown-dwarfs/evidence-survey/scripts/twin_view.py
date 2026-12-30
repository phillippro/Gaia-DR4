"""Compare the four host models for Luhman 16 from completed compact results.
Evidence paths are kept separate. Quantiles summarize per-run quantiles.
"""
from robust_summary import *
import itertools

def readall():
    raw=stack('twins/fit_*.csv');paths=stack('twins/bridge_*.csv')
    fits=[];pairs=[];probs=[];more=[]
    edges={'02':'B0','13':'AB_A','01':'A0','23':'AB_B'}
    cases=sorted(set(r['case'] for r in paths))
    for c in cases:
        h=[r for r in paths if r['case']==c];d=[r for r in raw if r['case']==c]
        runs=sorted(set(int(a['rep']) for a in h))
        for t in runs:
            rr=[r for r in h if int(r['rep'])==t]
            zz={r['j']:float(r['logz']) for r in d if int(r['rep'])==t}
            assert len(rr)==len(zz)==4
            u=dict(case=c,rep=t)
            for r in rr:
                i,j=r['small'],r['large'];e=edges[i+j]
                assert abs(zz[j]-zz[i]-float(r['nested']))<1e-7
                for k in ('nested','overlap','half','bridge','diff'):u[k+'_'+e]=float(r[k])
            u['closure']=u['bridge_A0']+u['bridge_AB_A']-u['bridge_B0']-u['bridge_AB_B']
            u['viaA']=u['bridge_A0']+u['bridge_AB_A']
            u['viaB']=u['bridge_B0']+u['bridge_AB_B']
            u['BA']=u['bridge_B0']-u['bridge_A0']
            u['mix']=lse([u['bridge_B0'],u['viaA']])-lse([0,u['bridge_A0']])
            pairs.append(u)
        a=[r for r in pairs if r['case']==c]
        meta=[r for r in d if int(r['rep']) in runs]
        assert len(meta)==4*len(runs)
        band={'long':'10-1000','alias':'200-230','exalias':'200-230','Apeak':'27-30','Bpeak':'43-49',
              'short':'1-100','exshort':'1-100'}.get(c,'10-300')
        z=dict(case=c,period=band,reps=len(runs),**{k:int(d[0][k]) for k in ('n_A','n_B','images','nrv')},
               overlap=min(floats(h,'overlap')),closure=max(abs(r['closure']) for r in a),
               half=max(floats(h,'half')),ess=min(floats(meta,'ess')),nested_gap=max(abs(x) for x in floats(h,'diff')))
        for k in list(edges.values())+['viaA','viaB','BA','mix']:
            vals=[r[('bridge_' if k in edges.values() else '')+k] for r in a]
            z['ln_'+k]=median(vals)
            for f,tag in zip((median,min,max),('','_min','_max')):z['BF_'+k+tag]=exp(f(vals))
        probs.append(z)
        for j in range(4):
            x=[r for r in meta if int(r['j'])==j];q=dict(case=c,model=('0','A','B','AB')[j],reps=len(runs))
            for k in x[0]:
                if k not in 'case j rep seed algorithm n_live dim ncall n n_A n_B images nrv seconds'.split():
                    q[k]=median(floats(x,k))
            fits.append(q)
            for b in 'AB':
                if b+'_'+'p28' not in x[0]:continue
                z=dict(case=c,model=q['model'],side=b)
                for k in ('P','m','a','K','e','frac'):
                    for p in ('05','16','50','84','95'):z[k+p]=q[k+b+p]
                for key in ('above1','above5','p28','p46','p214','p16'):z[key]=q[b+'_'+key]
                z.update(m95_lo=min(floats(x,'m'+b+'95')),m95_hi=max(floats(x,'m'+b+'95')))
                more.append(z)
    summary('twin_runs',pairs);summary('twin_odds',probs);summary('twin_fits',fits);summary('twin_intervals',more)
    # Predictive decomposition for *adding* the last three visits. These
    # differences cancel common normalization terms and reuse no visits.
    pred=[]
    for base,ext in [('robust','extended'),('strict','exstrict'),('all','exall'),('solo','exsolo'),
                    ('mix','exmix'),('median','exmedian'),('noRV','exnoRV'),('alias','exalias'),('short','exshort')]:
        if not all(c in cases for c in [base,ext]):continue
        g,r=([t for t in probs if t['case']==tag][0] for tag in (base,ext))
        assert r['images']==g['images']+3 and all(g[k]==r[k] for k in ('period','n_A','n_B','nrv'))
        for b in ['A0','B0','AB_A','AB_B','mix','BA']:
            pred.append(dict(fit=ext,train=base,test='FLC18_19_22',comparison=b,
                prior=g['BF_'+b],full=r['BF_'+b],relative=r['BF_'+b]/g['BF_'+b],
                lo=r['BF_'+b+'_min']/g['BF_'+b+'_max'],hi=r['BF_'+b+'_max']/g['BF_'+b+'_min']))
    summary('twin_predict',pred)
if __name__=='__main__':readall()
