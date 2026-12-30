"""Summary of mass-fraction tests in CD-35 2722 B. All ratios are conditional
on extraction and prior. Use a direct fit when the importance cells are sparse.
"""
from robust_summary import *
def analyze():
    p='spectral/profiles/'
    universe=stack(p+'cell_frac_*.csv')
    shown=[]
    for (shape,),g in group(universe,'shape').items():
        h=[t for t in g if t['band']=='all']
        assert len(h)==1 and len(g)==73
        for b in ['grid','period','mass']:
            u=[t for t in g if t['band']==b]
            assert abs(sum(floats(u,'prior'))-1.)<1.e-7 and abs(sum(floats(u,'prob'))-1.)<1.e-7
            assert abs(sum(float(t['prior'])*float(t['raw_BF'] or 0.) for t in u)-float(h[0]['raw_BF']))<1.e-6
        for t in g:
            row={k:t[k] for k in 'shape band lo hi q0 q1 prior flag status n ess max_weight'.split()}
            if not int(t['flag']):
                assert t['BF'] and abs(float(t['BF'])-float(t['prob'])*float(h[0]['BF'])/float(t['prior']))<1.e-6
                row.update({k:t[k] for k in 'BF low high prob P50 M05 M16 M50 M84 M95 K50 q50 alpha50 alpha95'.split()})
            shown.append(row)
    summary('cd_mass_cells',shown)
    fits=stack(p+'mass_test_*.csv')
    direct=[]
    for (key,),s in group(fits,'case').items():
        v,=[r for r in s if r['law']==r['rep']=='mix']
        law=[r for r in s if r['law']!='mix' and r['rep']=='mix']
        assert len(law)==7
        z=lse(floats(law,'ln_sat'))-lse(floats(law,'ln_null'))
        assert abs(z-log(float(v['mixed'])))<1.e-6
        a=dict(v,law_low=min(floats(law,'mixed')),law_high=max(floats(law,'mixed')))
        u=[r for r in shown if r['band']=='selected' and r['shape']==v['tag'] and
            all(abs(float(v[k])-float(r[j]))<1.e-6 for k,j in zip(['Plo','Phi','q0','q1'],['lo','hi','q0','q1']))]
        if u:
            r,=u;a.update(cell=r.get('BF',''),cell_status=r['status'])
        direct.append(a)
    summary('cd_mass_direct',direct)
if __name__=='__main__':analyze()
