"""Recover the survey-window response of the earlier position without reusing EDR3 motion."""
from pathlib import Path
from astropy.io import fits
import csv,sys,hashlib,numpy as np
from reduce_scans import load,save,sha

COLS=('hip_id gaia_source_id gaia_ra gaia_dec parallax_gaia pmra_hg pmdec_hg pmra_hg_error pmdec_hg_error '
      'pmra_pmdec_hg epoch_ra_hip epoch_dec_hip epoch_ra_gaia epoch_dec_gaia radial_velocity '
      'nonlinear_dpmra nonlinear_dpmdec chisq').split()
def run(rv,project,files,cat,folder,dvd=None):
    assert sha(cat)=='23684d583baaa236775108b360c650e79770a695e16914b1201f290c1826065c'
    stars=load(folder/'rv_stars.csv')
    lut={t['host']:t['hgca_id'] for t in load(rv/'input/hgca_ids.csv')}
    lutC={t['name']:t['edr3_source_id'] for t in load(project/'rv_feasibility/results/targets.tsv','\t') if t['match']=='pass'}
    val={int(t['hip']):int(lut[t['host']] if int(t['main']) else lutC[t['source_key']]) for t in stars if t['hip']}
    table=fits.getdata(cat,1)
    records={int(r['hip_id']):{k:r[k].item() for k in COLS} for r in table[np.isin(table['hip_id'],list(val))]}
    assert set(val)==set(records)
    cold={r['host'] for r in load(rv/'results/rv_proxy.csv') if r['regime']=='cold'}
    scans=[]
    manifest=[]
    for hip,edr in sorted(val.items()):
        row=records[hip]
        assert edr==row['gaia_source_id']
        names=[r['host'] for r in stars if r['hip']==str(hip)]
        source='absent'
        fn=None
        fmt=''
        if dvd:
            tag=f'{hip:06d}'
            f=dvd/('H'+tag[:3])/('HIP'+tag+'.d')
            if f.exists():
                meta=f.read_text().splitlines()[0].split()
                assert int(meta[0])==hip
                a=np.loadtxt(f,skiprows=1,ndmin=2)
                assert a.shape==(int(meta[2]),7)
                fmt=int(meta[4])
                p=a[:,[1,2,3,4,6]]
                fn=f
                source='dvd'
        if fn is None:
            aliases=[n.replace('check_', '') for n in names]
            extra=[n[:-1] for n in aliases if n[-1:] in ('A','B','a','b')]
            extra+=[u.replace('GJ','GL') for u in aliases if u.startswith('GJ')]
            for name in [*aliases,*extra,'HIP'+str(hip)]:
                base=files/'combined'/name
                f=base/(name+'_hip2.abs')
                if not f.is_file():continue
                ok=False
                for suf in ('_hipgaia.hg3','_hipgaia.hg2'):
                    ref=base/(name+suf)
                    if not ref.exists():continue
                    lines=ref.read_text().splitlines()
                    fields=dict(zip(lines[0].split(), lines[1].split()))
                    if fields.get('hip','')==str(hip):
                        ok=True;break
                if not ok:
                    source='unverified';continue
                p=np.loadtxt(f,skiprows=1,ndmin=2)[:,[2,3,4,5,7]]
                fn=f;source='local_HIP2'
                break
        n=0
        if fn:
            use=np.isfinite(p).all(axis=1)&(p[:,4]>0)
            p=p[use]
            if len(p):
                np.testing.assert_allclose(np.hypot(p[:,2],p[:,3]),1,atol=8e-5)
                assert np.max(np.abs(p[:,0]))<3
            n=len(p)
            if n:scans.append(np.c_[np.full(n,hip),p])
        manifest.append(dict(hip=hip,names='|'.join(names),source=source,format=fmt,n=n,cold=int(any(h in cold for h in names)),
                        sha256=sha(fn) if fn else ''))
    save(folder/'historical.csv',list(records.values()))
    save(folder/'hip_manifest.csv',manifest)
    np.savez_compressed(folder/'hip_scans.npz',**dict(zip('hip epoch pf cpsi spsi sres'.split(),np.concatenate(scans).T)))
    from collections import Counter
    print(len(val),Counter(r['source'] for r in manifest),Counter(r['source'] for r in manifest if r['cold']),sum(r['n'] for r in manifest))
if __name__=="__main__":run(*map(Path,sys.argv[1:]))
