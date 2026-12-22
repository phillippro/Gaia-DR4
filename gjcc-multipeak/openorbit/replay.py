"""Recompute OpenOrbit membership and recovery from saved fits. No refitting."""
import argparse,csv,json,math,hashlib,sys
from collections import Counter,defaultdict
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def audit(r):
    """Recheck the final cuts. The upstream solution and extension choice are frozen."""
    def num(key):return float(r[key] or 'nan')
    if r['first_pass']=='1':
        assert r['status']=='orbital' and r['uncertainty_valid']=='1' and r['search_boundary']=='0'
        assert num('a0_over_error')>5 and num('parallax_over_error')>5 and num('reduced_chi2_orbit')<2
        p=num('period_days');alt=num('runner_up_period');gap=num('gap')
        distinct=abs(alt-p)>=3*num('sigma_period_days') and (p<=1000 or alt<.5*p)
        dbic=num('scan_angle_delta_bic')
        scan=(dbic>=10 and dbic+gap>=90) if p<=1000 else num('scan_angle_delta_bic_h3')>=10
        assert bool(scan and (not distinct or gap>=5)) == (r['rule_A']=='1')
    else:
        assert r['rule_A']=='0'
    memb=r['triage_pass']=='1' and r['first_pass']=='1' and r['rule_A']=='1' and num('M_G_fit')<22
    assert memb == (r['in_catalog']=='1') == (r['reason']=='passed')
    return memb

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--fits',type=Path,default=ROOT/'fits.csv')
    p.add_argument('--verify-y',action='store_true',help='regenerate the common injections and compare row hashes')
    p.add_argument('--ml-cache',type=Path,help='also check paired ML cache files, if available')
    p.add_argument('--partial',action='store_true',help='allow fewer templates for a progress check')
    count=p.add_mutually_exclusive_group()
    count.add_argument('--m',type=int,default=8)
    count.add_argument('--all',action='store_true',help='all trials in layout.csv')
    p.add_argument('--limit',type=float,default=.05,help='strict fractional period tolerance')
    p.add_argument('--layout',type=Path,default=ROOT.parent/'benchmark/layout.csv')
    p.add_argument('--data',type=Path,default=ROOT.parent/'newtest/SB.json')
    a=p.parse_args()
    with a.layout.open() as f: layout={r['source_id']:r for r in csv.DictReader(f)}
    if a.all and a.fits==ROOT/'fits.csv':a.fits=ROOT/'fits_all.csv'
    fields='source_id trial slot kind status uncertainty_valid search_boundary a0_over_error parallax_over_error reduced_chi2_orbit period_days runner_up_period gap sigma_period_days scan_angle_delta_bic scan_angle_delta_bic_h3 rule_A triage_pass M_G_fit first_pass in_catalog reason y_sha256 period cpu_s'.split()
    with a.fits.open() as f: rows=[{k:r[k] for k in fields} for r in csv.DictReader(f)]
    if a.ml_cache:
        import numpy as np
    if a.verify_y:
        sys.path.insert(0,str(ROOT.parent/'benchmark'));sys.dont_write_bytecode=True
        from draws import make
        data=json.loads(a.data.read_text())
    counts=defaultdict(Counter);reason=defaultdict(Counter);by_sid=defaultdict(list)
    for r in rows:by_sid[r['source_id']].append(r)
    if not a.partial:assert set(by_sid)==set(layout)
    for sid,rr in by_sid.items():
        split=layout[sid]['split'];m0=int(layout[sid]['n_per_type'])
        m=m0 if a.all else a.m
        assert len(rr)==4*m and len({r['trial'] for r in rr})==4*m
        if a.verify_y:z=make(data[sid])
        if a.ml_cache:
            with np.load(a.ml_cache/f'f{sid}.npz',allow_pickle=False) as f:
                ml={k:f[k] for k in ['kind','period','y_hash']}
        for r in rr:
            k=int(r['kind']);slot=int(r['slot']);i=int(r['trial'])
            assert 0<=k<=3 and 0<=slot<m and i==k*m0+slot
            if a.verify_y:
                assert int(z['kind'][i])==k
                h=hashlib.sha256(z['Y'][i].astype('<f8',copy=False).tobytes()).hexdigest()
                assert h==r['y_sha256'],(sid,i,h,r['y_sha256'])
            if a.ml_cache:
                assert int(ml['kind'][i])==k
                assert ml['y_hash'][i].decode()==r['y_sha256']
                assert np.isclose(ml['period'][i],float(r['period']),equal_nan=True)
            det=audit(r);p=float(r['period_days'] or 'nan');pt=float(r['period'])
            fitted=r['status'].startswith('orbital') and math.isfinite(p) and p>0
            correct=fitted and k>=2 and abs(p/pt-1)<a.limit
            reason[split][r['reason']]+=1
            for tag in [str(k),'positive' if k>=2 else 'negative']:
                counts[split,tag].update(n=1,triage=int(r['triage_pass']),fitted=int(fitted),
                    first_pass=int(r['first_pass']),in_catalog=int(det),period_ok=int(correct),
                    accepted_period_ok=int(det and correct),cpu_s=float(r['cpu_s']))
    print('split,kind,n,triage,fitted,first_pass,in_catalog,period_ok,accepted_period_ok,cpu_s')
    for (split,tag),c in sorted(counts.items()):
        out=[split,tag]+[c[x] for x in 'n triage fitted first_pass in_catalog'.split()]
        out+=[c[x] if tag in ('positive','2','3') else '' for x in ('period_ok','accepted_period_ok')]
        print(*out,round(c['cpu_s'],3),sep=',')
    for split,c in sorted(reason.items()):print(split,c,file=sys.stderr)
if __name__=='__main__':main()
