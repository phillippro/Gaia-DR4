"""Reconstruct Hipparcos 2 scan astrometry from ESA's Java IAD for the CLS sample.

Python 3.11+, numpy, pandas, pyarrow. Output is in the Hipparcos frame; x east
and y north project onto the scan as s*x+c*y. The column 'y' itself is the
observed abscissa in mas relative to the catalogue reference direction at
J1991.25. Use the reference direction for a coordinate transformation only.
Do not also fit the HIP catalogue astrometric parameters as independent data.
"""
from pathlib import Path
from itertools import combinations_with_replacement, islice
from urllib.request import urlopen
from zipfile import ZipFile
import argparse,hashlib,shutil,re
import pandas as pd
import numpy as np

URL='https://www.cosmos.esa.int/documents/532822/6470227/ResRec_JavaTool_2014.zip/a58ad12e-cffb-f959-0ed5-2ae26899f61a?t=1631109433177&download=true'
SHA='db850403b396ebfa493a5f457530edfac2c2fab33ad2c8795eb70c0e5a828b59'
KEYS=('hip mce nres nc isol_n sce f2 f1 hp bv varann nob nr ra dec plx pmra pmdec '
      'e_ra e_dec e_plx e_pmra e_pmdec dpmra dpmdec e_dpmra e_dpmdec '
      'ddpmra ddpmdec e_ddpmra e_ddpmdec upsra upsdec e_upsra e_upsdec cosmic').split()
def checked_zip(path):
    if not path.exists():
        path.parent.mkdir(parents=True,exist_ok=True)
        tmp=path.with_suffix('.zip.part')
        with urlopen(URL,timeout=360) as src,tmp.open('wb') as out:
            shutil.copyfileobj(src,out,1024*1024)
        with tmp.open('rb') as f:
            if hashlib.file_digest(f,'sha256').hexdigest()!=SHA:
                raise ValueError('ESA IAD checksum mismatch')
        tmp.replace(path)
    with path.open('rb') as f:
        if hashlib.file_digest(f,'sha256').hexdigest()!=SHA:
            raise ValueError('ESA IAD checksum mismatch')
    return ZipFile(path)

def unpack(raw):
    lines=raw.decode('ascii').splitlines()
    values=[float(z) if '---' not in z else np.nan for i in (6,8,10)
            for z in lines[i].lstrip('# ').split()]
    h=dict(zip(KEYS,values,strict=True))
    for k in ('hip','nres','nob','nr','nc','isol_n'):
        h[k]=int(h[k])
    data=np.fromstring(' '.join(lines[13:]),dtype=float,sep=' ').reshape(-1,7)
    if len(data)!=h['nres'] or h['nob']>len(data):
        raise ValueError(h)
    return h,data

def matrix(rows,k=5):
    _,t,p,s,c=rows.T[:5]
    out=np.column_stack((s,c,p,t*s,t*c))
    if k>=7: out=np.column_stack((out,(t*t-.81)[:,None]*out[:,:2]/2))
    if k>=9: out=np.column_stack((out,(t**3-1.69*t)[:,None]*out[:,:2]/6))
    return out

def align(rows,n):
    """Brandt et al. 2021 (HTOF). Minimize the five-parameter residual gradient.

    Each dropped geometry record shifts all subsequent geometry by one. Use
    cumulative sums to test every deletion pattern in chunks. Residuals
    and errors are kept in original order up to NOB, including marked rejects.
    """
    extra=len(rows)-n
    if not extra:return np.arange(n)
    if extra>3:raise ValueError('Use HTOF table for >3 rows to realign')
    x=matrix(rows)
    res,sig=rows[:n,5:].T
    w=np.divide(res,sig*sig,out=np.zeros_like(res),where=sig>0)
    prefixes=np.stack([np.vstack((np.zeros(5),np.cumsum(x[j:j+n]*w[:,None],axis=0)))
                       for j in range(extra+1)])
    deltas=prefixes[:-1]-prefixes[1:]
    it=combinations_with_replacement(range(n+1),extra)
    cost=np.inf
    while batch:=list(islice(it,16384)):
        idx=np.asarray(batch)
        gradients=prefixes[-1,-1]+deltas[np.arange(extra),idx].sum(axis=1)
        sums=(gradients**2).sum(axis=1)
        best=sums.argmin()
        if sums[best]<cost:
            cost=sums[best]
            dropped=idx[best]+np.arange(extra)
    return np.delete(np.arange(len(rows)),dropped)

def reduce_one(raw,name,sid,hip):
    h,a=unpack(raw)
    if h['hip']!=hip:raise ValueError('Wrong HIP')
    n=h['nob']; k=max(5,h['isol_n']%10)
    if h['isol_n']%10==3:raise ValueError('VIM solution needs separate model')
    ix=align(a,n)
    valid=a[:n,6]>0
    geo=ix[valid]
    rid=np.flatnonzero(valid)
    X=matrix(a[geo],k)
    res,err=a[rid,5:].T
    nu=len(res)-k
    f=(1-2/(9*nu)+h['f2']*np.sqrt(2/(9*nu)))**1.5
    coeff=[0,0]+[h[key] for key in 'plx pmra pmdec dpmra dpmdec ddpmra ddpmdec'.split()]
    yy=res+X@coeff[:k]
    Aw=X/err[:,None]
    delta=np.linalg.lstsq(Aw,res/err,rcond=None)[0]
    sdiag=np.sqrt(np.diag(np.linalg.inv(Aw.T@Aw)))*f
    formal=np.array([h[key] for key in 'e_ra e_dec e_plx e_pmra e_pmdec'.split()])
    h.update(name=name,source_id=sid,n_ok=len(res),extra=len(a)-n,method='java_partial' if len(a)>n else 'java_as_is',
             offmax=abs(delta[:5]).max(),errmax=abs(sdiag[:5]-formal).max(),
             infl=f,reject_count_ok=(n-len(res)==h['nr']),raw_hash=hashlib.sha256(raw).hexdigest(),
             removed=' '.join(map(str,np.setdiff1d(np.arange(len(a)),ix))))
    h['iad_ok']=np.isfinite(yy).all() and np.isfinite(err*f).all() and (err*f>0).all()
    h['iad_strict']=h['iad_ok'] and h['offmax']<.12 and h['errmax']<.04 and h['reject_count_ok']
    iorb,t,pf,s,c=a[geo,:5].T
    tab=pd.DataFrame(dict(hip=hip,source_id=sid,name=name,row_geo=geo,row_res=rid,iorb=iorb.astype(int),
                          t=t,pf=pf,s=s,c=c,res=res,sres=err,sig=err*f,y=yy))
    return h,tab

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--targets',type=Path,default=Path('../snowline/rv_feasibility/results/targets.tsv'))
    p.add_argument('--zip',type=Path,default=Path('ResRec_JavaTool_2014.zip'))
    p.add_argument('--out',type=Path,default=Path('.'))
    args=p.parse_args()
    base=pd.read_table(args.targets,dtype=str)
    stars=base[(base.match=='pass')&(pd.to_numeric(base.kept_visits)>=13)]
    if len(stars)!=490 or stars.hip.nunique()!=490 or stars.dr4_source_id.nunique()!=490:
        raise ValueError("Expected 490 distinct CLS matches with retained DR4 observations")
    rows=[]; refs=[]
    with checked_zip(args.zip) as arc:
        entries={int(m[1]):v for v in arc.namelist() if not v.startswith('__MACOSX') and (m:=re.search(r'/H(\d{6})\.d$',v))}
        for star in stars.itertuples():
            hip=int(star.hip)
            try:
                ref,scans=reduce_one(arc.read(entries[hip]),star.name,int(star.dr4_source_id),hip)
            except Exception as err:
                print('Failed:',hip,repr(err))
                continue
            refs.append(ref);rows.append(scans)
    ref=pd.DataFrame(refs).sort_values('hip',ignore_index=True)
    scans=pd.concat(rows,ignore_index=True).sort_values(['hip','row_res'],ignore_index=True)
    print(ref.groupby(['extra','isol_n']).iad_strict.agg(['sum','size']))
    print(ref.loc[~ref.iad_strict,['hip','name','offmax','errmax','isol_n','n_ok','extra','reject_count_ok']].to_string(index=False))
    print('Number of sources and accepted scans:',len(ref),len(scans))
    assert ref.iad_ok.all() and len(scans)==ref.n_ok.sum() and not scans.duplicated(['hip','row_geo']).any()
    args.out.mkdir(parents=True,exist_ok=True)
    ref.to_parquet(args.out/'ref.parquet',index=False,compression='zstd')
    scans.to_parquet(args.out/'scans.parquet',index=False,compression='zstd')
    if len(ref)!=len(stars):raise ValueError('Incomplete reduction')

if __name__=='__main__':main()
