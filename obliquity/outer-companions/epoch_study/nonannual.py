"""Use paired injection draws with the same annual peak veto as the outcome."""
from census import *
def main():
    a=csvread(R/'gaia_hosts.csv')
    data=epochs();rows=[];efficients=[]
    for j,(st,r) in enumerate(zip(samples(),a)):
        o=system(st,data[st['source_id']]);ids=o['ids'];z=o['z']
        rng=np.random.default_rng(SEED+14000+j)
        # Replay all preceding draws from stress.py without recomputing the periodograms.
        for n in [2999,512,512,512]:
            rng.normal(size=(len(z),n));rng.normal(size=(ids[-1]+1,n))
        v,k,_=power(o,z)
        res=project(o['Q'][k[0]],z) if int(r['flag']) else z
        b,eff=injections(o,st,rng,float(r['critical_score']),res,exclude_annual=True)
        rows.extend(b)
        efficients.append(dict(host=st['host'],source_id=st['source_id'],**{k:v for k,v in eff.items() if k!='noise_flag'}))
        if j%75==0:print(j,flush=True)
    ref=csvread(R/'sensitivity.csv')
    assert len(rows)==len(ref)
    for r,t in zip(rows,ref):
        assert r['host']==t['host'] and r['n']==int(t['n'])
        assert r['flagged']<=int(t['flagged']) and r['period_recovered']<=int(t['period_recovered'])
    write(R/'nonannual_injections.csv',rows)
    write(R/'nonannual_efficiency.csv',efficients)
    print('Verified all',len(rows),'paired host, mass and period cells')
if __name__=='__main__':main()
