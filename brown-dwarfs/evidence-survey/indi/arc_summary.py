"""Normalize each interacting evidence by an independent prior survival rate.

Aggregate repeated binary draws before diagnosing effective sample sizes.
Never normalize by the number of survivors in the likelihood expectation.
"""
from null_summary import assess
from model import *
from collections import defaultdict
def load_reps(path,cell,j,settings):
    result=[]
    for tag in settings:
        rows=[r for p in sorted((D/path).glob(f'{tag}_{cell}_{j}_*.csv'))
              for r in read(path+'/'+p.stem)]
        k=4 if rows[0]['case']=='full' or tag.endswith(('Q','Qpr')) else 2
        assert len(rows)==int(rows[0]['ng'])*int(rows[0]['n'])*k*(1 if path=='arcprior' else 2)
        assert len({(r['rep'],r['block'],r['i'],r.get('law')) for r in rows})==len(rows)
        assert {int(r['rep']) for r in rows}==set(range(k))
        result.extend(rows)
    return result
def summarize(cell,key,pilots,priors):
    evidence=[];support=[];rare=[]
    for j in [1,2]:
        r=load_reps('arcprior',cell,j,priors.split(','))
        s=load_reps('arc',cell,j,pilots.split(','))
        assert len({q['years'] for q in r+s})==1
        assert len({q['seed'] for q in s})==len({q['rep'] for q in s})*len(pilots.split(','))
        f=np.mean([int(q['keep']) for q in r])
        def ids(g):return sorted(set(q['rep'] for q in g))+['mix']
        for rep in ids(r):
            u=r if rep=='mix' else [v for v in r if v['rep']==rep]
            v=dict(cell=cell,summary=key,j=j,rep=rep,n=len(u),frac=np.mean([int(q['keep']) for q in u]),
                   count=sum(int(q['keep']) for q in u),years=r[0]['years'],priors=priors)
            for what in set(a['status'] for a in r):v[what]=sum(q['status']==what for q in u)
            support.append(v)
        for law in ['ellipse','dynamical']:
            for rep in ids(s):
                d=[q for q in s if q['law']==law and (q['rep']==rep or rep=='mix')]
                assert len(d)
                a=assess(d);rec=dict(cell=cell,summary=key,case=s[0]['case'],j=j,law=law,rep=rep,
                    estimation=pilots,years=r[0]['years'],support=f,support_n=len(r),**a)
                rec['bf']=rec['unconditional']/(f if law=='dynamical' else 1.)
                rec['mass_min']=min(float(q['trial']) for q in d)
                rec['mass_max']=max(float(q['trial']) for q in d)
                rec['normal']=np.mean([np.exp(float(q['correction'])) for q in d])
                evidence.append(rec)
                print(cell,law,j,rep,len(d),round(rec['bf'],7),round(a['n_eff_binary'],1),round(a['peak_binary'],5),flush=True)
                if rep=='mix':
                    for rank,t in enumerate(sorted([q for q in d if int(q['keep'])],key=lambda q:-float(q['logw']))[:8]):
                        rare.append(dict(summary=key,rank=rank+1,**t))
    save('arcstats/survival_'+key,support)
    save('arcstats/top_'+key,rare)
    save('arcstats/evidence_'+key,evidence)
if __name__=='__main__':summarize(*sys.argv[2:])

