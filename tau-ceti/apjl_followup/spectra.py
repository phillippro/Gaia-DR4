"""Build dated series from public observations, with one record per observing night."""
from paths import *
import json
from functools import lru_cache
NAMES={10700:'HD10700',190248:'GJ780',2151:'GJ19',23249:'GJ150.0',30652:'GJ178'}
def viz(key):
    f=RAW/(key+'.tsv')
    a=pd.read_csv(f,sep='\t',comment='#',dtype=str).iloc[2:].copy()
    for k in a.columns:
        a[k]=a[k].str.strip().replace('',np.nan)
        if k!='Name':a[k]=pd.to_numeric(a[k],errors='raise')
    return a
def nightly(d,hd,tag):
    d=d[['era','t','rv','sigma']].dropna().copy()
    assert np.isfinite(d[['t','rv','sigma']]).all().all() and (d.sigma>0).all()
    bins=[]
    for (era,n),s in d.groupby(['era',np.floor(d.t).astype(int)]):
        w=s.sigma.to_numpy()**-2
        bins.append(dict(HD=hd,series=tag,era=era,night=n,t=np.average(s.t,weights=w),
                    rv=np.average(s.rv,weights=w),sigma=w.sum()**-.5,n=len(s),swithin=s.rv.std()))
    return pd.DataFrame(bins).sort_values('t')
def harps(hd):
    a=viz('rvbank_'+NAMES[hd])
    assert (a.Name==NAMES[hd]).all()
    use=(a.Flag==0)&(a.e_DRVmlcnzp>0)&np.isfinite(a.DRVmlcnzp+a.BJD)
    s=a[use].rename(columns=dict(BJD='t',DRVmlcnzp='rv',e_DRVmlcnzp='sigma')).copy()
    s['era']=np.where(s.t<2457174.5,'HARPS03','HARPS15')
    assert s.t.between(2452500,2458500).all() and not s.t.duplicated().any()
    return nightly(s,hd,'RVBank'),len(a)
def extract_dace(hd):
    data=json.loads((RAW/('dace_'+str(hd)+'.json')).read_text())['parameters']
    keys='rv_id rjd rv rv_err drs_qc ins_mode ccf_mask instrument_name status_public target_catname drs_id source_product_file_ext is_latest_drs'.split()
    a=pd.DataFrame({p['variableName']:next(v for k,v in p.items() if k.endswith('Values'))
          for p in data if p['variableName'] in keys})
    assert a.status_public.all() and a.rv_id.is_unique
    return a
def cir(ext='POSTDRS_A'):
    a=extract_dace(128898)
    assert set(a.target_catname)=={'* alf Cir'} and set(a.instrument_name)=={'HARPS03'}
    sel=a.drs_qc & a.is_latest_drs & (a.source_product_file_ext==ext)&(a.rv_err>0)&np.isfinite(a.rv)
    z=a[sel].copy()
    assert z.rjd.nunique()==len(z)==4970
    d=z.rename(columns={'instrument_name':'era','rv_err':'sigma'})
    d['t']=d.rjd+2400000.
    return nightly(d,128898,'DACE' if ext=='POSTDRS_A' else 'DACE_tell')
def sophie():
    a=viz('rv113337')
    assert len(a)==266 and set(a.Flag)=={0,1}
    d=pd.DataFrame(dict(t=a.BJD+2454000.,rv=1e3*a.RV,sigma=1e3*a.e_RV,
                          era=np.where(a.Flag==0,'SOPHIE','SOPHIE+')))
    return nightly(d,113337,'SOPHIE')
def archive():
    rows=[];audit=[]
    def include(a,m):
        rows.append(a)
        audit.append(dict(HD=int(a.HD.iloc[0]),series=a.series.iloc[0],available=m,accepted=int(a.n.sum()),
             nights=len(a),span=np.ptp(a.t.to_numpy()),epochs=a.era.nunique(),median_error=a.sigma.median(),
             residual_sd=(a.rv-a.groupby('era').rv.transform('mean')).std()))
    for hd in NAMES:include(*harps(hd))
    include(cir(),4970)
    include(cir('POSTDRS_TELL_CORR_A'),4970)
    include(sophie(),266)
    a=out('elodie')
    include(a.assign(HD=33564,era='ELODIE',series='ELODIE',n=1,night=np.floor(a.t).astype(int)).drop(columns='plotted_oc'),15)
    a=read(UP/'inputs/tau_lick.tsv').copy()
    assert len(a)==608 and a.n.sum()==638
    a['era']='Lick_'+a.era
    include(a.assign(series='Fischer'),638)
    a=viz('lick30652')
    assert len(a)==49 and set(a.Name)=={'30652'}
    a['era']='Lick_'+a.CCD.astype(str)
    a.loc[(a.CCD==8)&(a.JD+2400000.<2451910.5),'era']='Lick_early8'
    include(nightly(a.rename(columns={'RVel':'rv','e_RVel':'sigma'}).assign(t=a.JD+2400000.),30652,'Fischer'),49)
    a=out('lick_fig1')
    for h in GIANTS:
        s=a[a.HIP==h].copy()
        assert s.err.notna().all()
        d=s[['HD','JD','rv','err']].rename(columns={'JD':'t','err':'sigma'})
        include(d.assign(era='Hamilton',series='Hekker',n=1,night=np.floor(d.t).astype(int)),len(s))
    q=pd.concat(rows,ignore_index=True).sort_values(['HD','series','t'])
    assert (q.sigma>0).all() and q.t.min()>2440000 and q.t.max()<2465000
    save('velocities',q,16)
    a=save('rv_coverage',audit)
    print(a.round(2).to_string(index=False))
def select(d,hd,mode='primary'):
    z=d[d.HD==hd].copy()
    if mode=='alt_tell':z=z[z.series=='DACE_tell']
    else:
        z=z[z.series!='DACE_tell']
        if hd==30652 and mode!='all_lick':z=z[z.series!='Fischer']
        if hd==10700 and mode=='harps':z=z[z.series=='RVBank']
        if hd==10700 and mode=='lick':z=z[z.series=='Fischer']
        if hd==190248 and mode=='omit_single_night':z=z[z.night!=2457641]
    return z.sort_values('t').reset_index(drop=True)
if __name__=='__main__':archive()
