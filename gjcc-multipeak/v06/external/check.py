"""Verify sky and source separation, reconstruct G selection, and tabulate the blind parent without any pipeline scores."""
from pathlib import Path
import csv,sys,bisect,json,hashlib
D=Path(__file__).resolve().parent
def read(p):
    return list(csv.DictReader(p.open()))
def sha(p):
    with p.open('rb') as fp:return hashlib.file_digest(fp,'sha256').hexdigest()
def main(old):
    f=D/'field'
    s=read(f/'selection.csv');h=read(D/'host/hosts.csv');v=read(f/'status.csv')
    ids={r['source_id'] for r in s}
    assert len(s)==len(v)==len(h)==len(ids)
    oldreg={r['region'] for src in ('field/files.csv','hybrid/external/field/files.csv','multi/external/field/files.csv') for r in read(old/src)}
    oldids={k:{r['source_id'] for r in read(old/k)} for k in ('field/selection.csv','hybrid/external/field/selection.csv','multi/external/field/selection.csv','epoch/split.csv','newtest/selection.csv','rv/sample.csv')}
    assert oldreg==set((f/'exclude.txt').read_text().split())
    regions=list(dict.fromkeys(r['region'] for r in s))
    assert len(regions)==12
    for r in regions:
        assert all(y[:2]!=r[:2] for y in oldreg)
        k=int(r[0],16)
        for digit in r[1:]:k=4*k+int(digit)
        shift=35+2*(13-len(r))
        assert all((int(x['source_id'])>>shift)==k for x in s if x['region']==r)
        assert all((int(x)>>shift)!=k for group in oldids.values() for x in group)
    for k,oldid in oldids.items():
        assert not ids&oldid,(k,len(ids&oldid))
    for a,b,c in zip(s,h,v):
        assert a['source_id']==b['source_id']==c['source_id']
        assert a['region']==b['region']==c['region']
        assert float(a['phot_g_mean_mag'])==float(b['G'])==float(c['G'])<16
        assert bisect.bisect_right([12,14,15],float(b['G']))==int(b['g_bin'])
        assert (b['usable']=='True')==(int(c['n_usable'])>=30 and float(c['span_yr'])>=1)
        assert b['tap_status'] in ['ap_xp','no_ap_xp']
    def stat(rows):
        valid=[r for r in rows if r['usable']=='True' and r['valid']=='True' and r['method']=='FLAME']
        return {'n_source':len(rows),'n_ap':sum(r['tap_status']=='ap_xp' for r in rows),'n_ast':sum(r['usable']=='True' for r in rows),'n_selected':len(valid),'by_g':[sum(r['g_bin']==str(k) for r in valid) for k in range(4)]}
    summary=dict(draw_seed=271231,regions=regions,grouped={r:stat([q for q in h if q['region']==r]) for r in regions},
       overall=stat(h),source_overlap={k:len(z&ids) for k,z in oldids.items()},
       file_sha256={p.relative_to(D).as_posix():sha(p) for p in [f/'selection.csv',f/'status.csv',f/'SB.json.gz',D/'host/hosts.csv']})
    print(json.dumps(summary,indent=2))
    if '--write' in sys.argv:(D/'counts.json').write_text(json.dumps(summary,indent=2)+'\n')
    else:
        prior=json.loads((D/'counts.json').read_text())
        assert prior==summary
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--previous',type=Path,default=D.parent.parent);p.add_argument('--write',action='store_true')
    main(p.parse_args().previous)
