"""Log-evidence averaging and nightly calibration mixture. Compare only like with like."""
import numpy as np,csv
from scipy.special import logsumexp
from disjoint import D,save
def rows(pattern):
    return [r for p in sorted(D.glob(pattern)) for r in csv.DictReader(open(p))]
def lm(x):return logsumexp(x)-np.log(len(x))
def by_key(records,*keys):
    d={}
    for r in records:
        d.setdefault(tuple(r[k] for k in keys),[]).append(r)
    return d
def spectral():
    table=by_key(rows('cd_jobs_??_?.csv'),'series','control','kind','period','holdout')
    out=[]
    comparisons=[('E','all','null','all'),('E','target','null','all'),
                 ('E','target','E','short_alias'),('E','target','E','long_alias'),
                 ('E','target','sixmonth','all'),('E','all','sixmonth','all'),
                 ('E','all','C','all'),('E','all','CC','all'),('E','all','EC','all')]
    for s,c in sorted(set(k[:2] for k in table)):
        def vals(m,p,l):
            return np.array([float(r['lnz']) for r in table[s,c,m,p,l]])
        for a,p,b,q in comparisons:
            if (s,c,b,q,'full') not in table:continue
            x=vals(a,p,'full');y=vals(b,q,'full')
            r=dict(series=s,control=c,model=a,band=p,against=b,other_band=q,log_bf=lm(x)-lm(y),
                min_logbf=min(x-y),max_logbf=max(x-y),ess_min=min(float(r['ess']) for r in table[s,c,a,p,'full']))
            for l in ['first','middle','last']:
                if (s,c,b,q,l) not in table:continue
                m,n=vals(a,p,l),vals(b,q,l)
                r['predict_'+l]=lm(x)-lm(m)-lm(y)+lm(n)
                r['n_'+l]=int(table[s,c,a,p,'full'][0]['n_train'])-int(table[s,c,a,p,l][0]['n_train'])
                r['predict_spread_'+l]=np.ptp(x-m-y+n)
            out.append(r)
    save('control_results.csv',out)
def comp():
    r=rows('capped_??.csv');assert len(r)==108,len(r)
    a={(u['case'],u['kind'],int(u['rep'])):u for u in r}
    b={(u['kind'],int(u['rep'])):float(u['lnz']) for u in rows('rv_draws_??.csv')}
    return a,b
def mixture(p):
    return {'paired':(1.-p)**2,'first_loose':p*(1.-p),'second_loose':p*(1.-p),'both_loose':p*p}
def weights(mix,model,rep,data,field='logz'):
    logs=np.array([np.log(w)+float(data[name,model,rep][field]) for name,w in mix.items()])
    z=logsumexp(logs)
    return z,dict(zip(mix.keys(),np.exp(logs-z)))
def joint():
    a,b=comp()
    ans=[]
    for label,mix in [('calibration_%.2f'%p,mixture(p)) for p in [.01,.05,.1,.25,.5]]+[(n,{n:1.}) for n in sorted({k[0] for k in a})]:
        for k in ['null','E','C','CC','EC']:
            if any((c,k,0) not in a for c in mix):continue
            def evid(field,v,rv=True):
                return np.array([weights(mix,v,r,a,field)[0]+(b[v,r] if rv else 0.) for r in range(2)])
            null=evid('logz','null');current=evid('logz',k);ecc=evid('logz','E')
            rvonly=lm([b[k,0],b[k,1]])-lm([b['null',0],b['null',1]])
            likelihood=lm(current)-lm(null)
            priors=np.exp(current-logsumexp(current))
            resp={c:sum(priors[r]*weights(mix,k,r,a)[1][c] for r in range(2)) for c in mix}
            eff=1./sum((priors[r]*weights(mix,k,r,a)[1][c])**2/float(a[c,k,r]['ess']) for r in range(2) for c in mix)
            ans.append(dict(calibration=label,model=k,relative_to_null=likelihood,relative_to_E=lm(current)-lm(ecc),
               original_rv_log_bf=rvonly,added_by_joint=likelihood-rvonly,
               spread=np.ptp(current-null),logz=lm(current),proposal_ess=eff,
               without_wide_rv=lm(evid('ast_logz',k))-lm(evid('ast_logz','null')),
               uniform_e=lm(evid('uniform_e',k))-lm(evid('uniform_e','null')),
               **{'weight_'+c:resp.get(c,'') for c in mixture(.1)}))
    save('calibration.csv',ans)
if __name__=='__main__':
    spectral();joint()
