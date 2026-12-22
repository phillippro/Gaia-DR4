"""Reproduce the colour-magnitude cut of OpenOrbit, section 5. Use v2.4 only."""
from pathlib import Path
import pandas as pd, numpy as np, json, hashlib
import argparse
I='source_id'
ROOT=Path(__file__).resolve().parent
def parts(nss,pattern):
    # Several old TAP ranges may have child retries. Prefer a successful parent only.
    all_parts=sorted(nss.glob(pattern+'.parquet'))
    for f in all_parts:
        if any(f!=g and f.stem.startswith(g.stem) for g in all_parts):
            continue
        yield f

def select(oo,nss,out):
    out.mkdir(exist_ok=True,parents=True)
    frames=[];last=-1; n=good=bright=0
    logs=[]
    for path in sorted(oo.glob('part*.parquet')):
        v=pd.read_parquet(path)
        assert v[I].dtype==np.int64 and (np.diff(v[I])>0).all() and v[I].iloc[0]>last
        last=v[I].iloc[-1]
        n+=len(v);good+=int((v.flag_bits==0).sum());bright+=int((v.phot_g_mean_mag<16).sum())
        with np.errstate(invalid='ignore',divide='ignore'):
            for name,pi in [('MG','parallax_corrected_mas'),('MG_raw','parallax')]:
                v[name]=v.phot_g_mean_mag.astype(float)+5*np.log10(v[pi].astype(float))-10
                v['cut_'+name]=v[name]>3.25*v.bp_rp.astype(float)+9.625
        frames.append(v[v.cut_MG|v.cut_MG_raw].copy())
        logs.append([path.name,len(v),hashlib.sha256(path.read_bytes()).hexdigest()])
    assert (n,good,bright)==(4141690,3670350,3298060),(n,good,bright)
    w=pd.concat(frames,ignore_index=True)
    s={'n':n,'ok':good,'bright':bright}
    for name in ['MG','MG_raw']:
        sel=w['cut_'+name]
        w['keep_'+name]=sel&(w.flag_bits==0)&(w[name]<=17)
        s[name]=[int(sel.sum()),int((sel&(w.flag_bits==0)).sum()),int(w['keep_'+name].sum())]
    print(s)
    w=w[w.keep_MG|w.keep_MG_raw].copy()
    types={i:[] for i in w[I]}
    s['nss']={}
    for tag,pattern in [('two','full_t[0-9]*'),('two_supp','full_ts'),('multi','full_m'),('multi_supp','full_ms'),('acc','ids_a[0-9]*'),('acc_supp','ids_as')]:
        count=0
        for path in parts(nss,pattern):
            table=pd.read_parquet(path,columns=[I] if tag.startswith('acc') else [I,'solution_type'])
            assert table[I].dtype==np.int64
            count+=len(table)
            logs.append([path.name,len(table),hashlib.sha256(path.read_bytes()).hexdigest()])
            for r in table[table[I].isin(types.keys())].itertuples():
                types[r.source_id].append((tag,getattr(r,'solution_type','Acceleration')))
        s['nss'][tag]=count
    assert list(s['nss'].values())==[5901111,37603,16681,1153,3365947,6888],s
    def label(x):
        rows=[z for t,z in x]
        if any(z in ('Orbital','AstroSpectroSB1','AstroSpectroSB2','VIMO') for z in rows):return 'primary'
        if any(z.startswith('Orbital') for z in rows):return 'alt_poor'
        if 'Acceleration' in rows:return 'acc_only'
        return 'no_astrometry'
    w['nss']=[label(types[i]) for i in w[I]]
    w['solutions']=['|'.join(a+':'+b for a,b in types[i]) for i in w[I]]
    w['fm']=(w.semi_major_axis/w.parallax_corrected_mas)**3*(365.25/w.period)**2
    w['snr']=w.semi_major_axis/w.semi_major_axis_error
    assert np.allclose(w.fm,w.mass_function_msun,rtol=1e-4)
    for name in ['MG','MG_raw']:
        z=w[w['keep_'+name]]
        s['nss_'+name]=z.nss.value_counts().to_dict()
        print(name,s['nss_'+name],z.solutions.value_counts().head(10))
    w=w.sort_values('fm')
    w.to_csv(out/'wd_union.csv',index=False)
    w=w[w.keep_MG].copy()
    w.to_csv(out/'wd_parent.csv',index=False)
    z=w[w.nss=='no_astrometry'].copy()
    z.to_csv(out/'wd_missing.csv',index=False)
    print(z[[I,'MG','bp_rp','period','snr','fm','solutions']].head(10))
    print(z.phot_g_mean_mag.median(),(z.snr>20).sum())
    (out/'selection.json').write_text(json.dumps(s,indent=2))
    pd.DataFrame(logs,columns=['file','n','sha256']).to_csv(out/'input_hashes.csv',index=False)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('oo',type=Path);a.add_argument('nss',type=Path);a.add_argument('out',type=Path)
    args=a.parse_args()
    select(**vars(args))
