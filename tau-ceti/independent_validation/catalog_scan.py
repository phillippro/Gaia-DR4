"""Optional cross-identification with pre-DR4 catalogues in the local archive."""
from pathlib import Path
import os,csv,hashlib,json,re
import pandas as pd
import numpy as np
from scipy.spatial import cKDTree

ROOT=Path(__file__).resolve().parent
INPUT=ROOT/'inputs'
SRC=INPUT

def digest(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for piece in iter(lambda:f.read(1<<20),b''):
            h.update(piece)
    return h.hexdigest()

def unit(r,d):
    a,b=np.deg2rad(r),np.deg2rad(d)
    return np.stack([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)],axis=-1)

def clean(s):
    return s.fillna('').astype(str).str.strip()

def sexa(r,d):
    try:
        a,b,c=[float(k) for k in r.split()]
        x,y,z=[float(k) for k in d.split()]
        return (15*(a+b/60+c/3600),(-1 if d.strip().startswith('-') else 1)*(abs(x)+y/60+z/3600))
    except Exception:
        return np.nan,np.nan

def save(name,table):
    table.to_csv(INPUT/(name+'.tsv'),sep='\t',index=False,float_format='%.14g')

def scan(dw,src=SRC,expected=48):
    families={}
    def get(f):
        path=dw/f
        families[f]=digest(path)
        return path
    def pp(name):
        return get('periodogram/data/'+name)
    def write():
        (INPUT/'catalog_hashes.json').write_text(json.dumps(families,indent=2)+'\n')
    h=pd.read_csv(pp('HIP_DR3.csv'),sep='|',dtype={'dr3_source_id':str},
             usecols=['dr3_source_id','hip_id','dr3_ra','dr3_dec','dr3_ruwe']).drop_duplicates('dr3_source_id')
    h=h.rename(columns={'dr3_source_id':'source_id'})
    sky=pd.read_csv(src/'sky.tsv',sep='\t',dtype={'source_id':str})
    d=sky.merge(h,on='source_id',validate='one_to_one')
    assert len(d)==expected and d.hip_id.nunique()==expected
    cols=['HIP','HD','SpType','MultFlag','CCDM','Ncomp','rho','HvarType','Qual','m_HIP','_RAJ2000','_DEJ2000']
    hip=pd.read_csv(pp('hip1.csv'),usecols=cols,encoding='latin1',sep='|',dtype=str)
    for k in cols:
        hip[k]=clean(hip[k])
    hip['hip_id']=pd.to_numeric(hip.HIP,errors='coerce')
    d=d.merge(hip,on='hip_id').drop(columns=['HIP'])
    d.HD=d.HD.astype(int)
    hg=pd.read_csv(get('data/HGCA_vEDR3.csv'),usecols=['hip_id','gaia_ra','gaia_dec','chisq'])
    d=d.merge(hg,on='hip_id',how='left',validate='one_to_one')
    # The Gaia identifier column in this local HGCA file is truncated. Use
    # the numeric HIP identifier and verify the match in angular coordinates.
    d['hg_sep']=np.linalg.norm(unit(d.dr3_ra,d.dr3_dec)-unit(d.gaia_ra,d.gaia_dec),axis=1)*206264.806
    assert len(d)==expected and d.hg_sep.max()<1.
    d=d.sort_values('hip_id').reset_index(drop=True)
    j2000=unit(d._RAJ2000.astype(float).to_numpy(),d._DEJ2000.astype(float).to_numpy())
    print('Matched',len(d),'HGCA max separation',d.hg_sep.max(),flush=True)
    sb=pd.read_csv(get('paper/BD/v1/sb9main.csv'),sep='|',encoding='latin1')
    orbit=pd.read_csv(get('paper/BD/v1/sb9orbit.csv'),sep='|',encoding='latin1',dtype=str).apply(clean)
    orbit.Seq=orbit.Seq.astype(int)
    sb['hip_id']=pd.to_numeric(sb.Name.str.extract('HIP +([0-9]+)')[0],errors='coerce')
    ra,de=np.array([sexa(x,y) for x,y in zip(sb.RAJ2000,sb.DEJ2000)]).T
    dist,index=cKDTree(j2000).query(np.nan_to_num(unit(ra,de)))
    sb['sep']=dist*206264.806
    sb['match_hip']=d.hip_id.to_numpy()[index]
    mask=(sb.sep<3.)|sb.hip_id.isin(d.hip_id)
    assert (sb.loc[mask,'sep']<5).all()
    ss=sb[mask].merge(orbit,on='Seq')
    ss=ss[['match_hip','Seq','Comp','Name','sep','Per','T0','e','omega','K1','K2','Grade','Ref']].copy()
    d['SB9']=d.hip_id.isin(ss.match_hip)
    save('sb_orbits',ss)
    vis=pd.read_csv(pp('orb6/orb6orbits.csv'),sep='|',encoding='latin1',dtype=str).apply(clean)
    vis['hip_id']=pd.to_numeric(vis.HIP,errors='coerce')
    u=vis[vis.hip_id.isin(d.hip_id)].copy()
    u.hip_id=u.hip_id.astype(int)
    d['ORB6']=d.hip_id.isin(u.hip_id)
    save('visual_orbits',u[['hip_id','WDS','DD','P','Punit','a','aunit','G','REF']].drop_duplicates())
    # Positional matches to the WDS summary file are cautionary only.
    lines=[]
    for line in get('binary/wdsweb_summ2.txt').open(encoding='latin1'):
        m=re.search(r'(\d{2})(\d{2})(\d{2}\.\d+)([+-]\d{2})(\d{2})(\d{2}\.\d+)\s*$',line)
        if m:
            r,e=sexa(' '.join(m.groups()[:3]),' '.join(m.groups()[3:]))
            lines.append([line[:10],line[10:23].strip(),line[51:56].strip(),line[57:62].strip(),line[63:68].strip(),r,e])
    w=pd.DataFrame(lines,columns=['wds','pair','last_rho','mag1','mag2','r','d'])
    dist,index=cKDTree(j2000).query(np.nan_to_num(unit(w.r,w.d)))
    w['hip_id']=d.hip_id.to_numpy()[index]
    w['match_sep']=dist*206264.806
    w=w[w.match_sep<=4.].copy()
    for k in ['last_rho','mag1','mag2']:
        w[k]=pd.to_numeric(w[k],errors='coerce')
    d['WDS_any']=d.hip_id.isin(w.hip_id)
    d['WDS_close']=d.hip_id.isin(w[w.last_rho<=10.].hip_id)
    save('wds_matches',w.drop(columns=['r','d']))
    # Match the NASA table by position. Its ID field uses DR2 while the
    # old local crossmatch contains rounded DR2 identifiers.
    n=pd.read_csv(pp('exoplanet_nasa_240718.csv'),usecols=['pl_name','gaia_id','pl_orbper','pl_controv_flag',
        'default_flag','hostname','ra','dec','pl_rvamp','pl_orbeccen','pl_orbtper','pl_orblper'])
    n=n[(n.default_flag==1)].dropna(subset=['ra','dec']).copy()
    dist,index=cKDTree(unit(d.dr3_ra,d.dr3_dec)).query(unit(n.ra,n.dec))
    n['sep']=dist*206264.806
    n['hip_id']=d.hip_id.to_numpy()[index]
    n=n[n.sep<2.]
    d['planet_archive']=d.hip_id.isin(n.hip_id)
    save('rv_archive',n[['hip_id','pl_name','sep','pl_orbper','pl_rvamp','pl_orbeccen','pl_orbtper','pl_orblper','pl_controv_flag']])
    save('identities',d)
    write()
    print('Number with catalogue flag',d[['SB9','ORB6','WDS_any','WDS_close','planet_archive']].sum().to_dict(),flush=True)
    nss={}
    for name in ['periodogram/data/NssTwoBodyOrbit_1.csv','data/gdr3/NssAccelerationAstro_1.csv','data/gdr3/NssNonLinearSpectro_1.csv']:
        for piece in pd.read_csv(get(name),comment='#',usecols=['source_id','nss_solution_type'],dtype=str,chunksize=25000):
            match=piece[piece.source_id.isin(d.source_id)]
            for r in match.itertuples():
                nss.setdefault(r.source_id,[]).append(r.nss_solution_type)
    d['DR3_NSS']=d.source_id.map(lambda k:','.join(sorted(nss.get(k,[]))))
    write()
    save('identities',d)
    print('DR3 NSS matches',nss,flush=True)

if __name__=='__main__':
    import sys
    if '--outer' in sys.argv or '--brightness' in sys.argv or '--captest' in sys.argv:
        INPUT=ROOT/('outer' if '--outer' in sys.argv else 'captest' if '--captest' in sys.argv else 'brightness')
        a=pd.read_csv(INPUT/'candidates.tsv',sep='\t',dtype={'source_id':str})
        sky=a[['source_id','dr3_ra','dr3_dec','side']].copy()
        sky.columns=['source_id','ra','dec','side']
        save('sky',sky)
        scan(Path(os.environ['DW']),INPUT,101 if '--outer' in sys.argv else 61 if '--captest' in sys.argv else 55)
    else:
        scan(Path(os.environ['DW']))
