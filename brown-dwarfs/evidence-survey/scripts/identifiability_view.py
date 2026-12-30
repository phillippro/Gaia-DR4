"""Collapse the fixed-waveform experiments and check the nested channel sets."""
from robust_summary import *
def main():
    names={r['id']:r['name'] for r in read('results/all_targets.csv')}
    files=stack('tables/known_wave_[0-9][0-9].csv')
    masks=stack('tables/known_wave_mask_[0-9][0-9].csv')
    g=group(files,'task period')
    assert len(g)==17*12 and len(files)==len(g)*8
    checks=[]
    for key,a in group(masks,'task period').items():
        rows=sorted(a,key=lambda r:int(r['mask']))
        n=len(rows)
        assert n in (8,16)
        assert len(set(r['mask'] for r in rows))==n
        v=floats(rows,'mean_d2')
        assert v[0]==0.
        for i,x in enumerate(v):
            for j,y in enumerate(v):
                if i&j==i:assert x<=y+1.e-6*max(1,y)
        h=g[key]
        p=next(r for r in h if float(r['mass'])==.4)
        for j,name in [(1,'Gaia'),(2,'Hip'),(3,'abs'),(4,'RVA'),(n-1,'AB')]:
            assert abs(float(p[name+'_acc'])-float(rows[j]['accuracy_04']))<1.e-8
        assert abs(sum(float(p['share_'+x]) for x in ['Gaia','Hip','RVA','relC'])-1.)<1.e-5
        assert max(floats(h,'orbit_max'))<1.e-6 and max(floats(h,'projection_rel'))<1.e-5
        for a0 in ('AB','B0','A0'):
            q=floats(sorted(h,key=lambda r:float(r['mass'])),a0+'_power')
            assert all(x<=y+1.e-9 for x,y in zip(q,q[1:]))
        checks.append(dict(hd=p['hd'],name=names[p['hd']],version=p['version'],period=key[1],n_masks=n,
                 matched_cost=v[0],scale04=.16*v[-1],prediction_max=p['orbit_max'],projection_rel=p['projection_rel']))
    assert len(checks)==len(g)
    final=[]
    for r in files:
        d=dict(name=names[r['hd']],primary=int(int(r['task'])<=14))
        d.update(r)
        final.append(d)
    summary('matched_tracks',final)
    summary('matched_checks',checks)
    summary('matched_masks',masks)
if __name__=='__main__':main()
