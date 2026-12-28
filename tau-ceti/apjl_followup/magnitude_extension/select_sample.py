"""Rebuild the five magnitude strata and Gaia queries from the original census."""
from pathlib import Path
import hashlib, csv, json
from urllib.parse import urlencode
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
BASE = ROOT.parent
RAW, DATA = ROOT/"raw", ROOT/"data"
TAP = "https://gea.esac.esa.int/tap-server/tap/sync?"
DATALINK = "https://gea.esac.esa.int/data-server/data?"
G_BINS = (6,9,12,15,18)
COLUMNS = "g.source_id,g.random_index,g.phot_g_mean_mag,g.bp_rp,g.ecl_lat,g.ecl_lon,g.parallax,g.parallax_error,g.radial_velocity,g.ruwe,g.astrometric_n_good_obs_al,f.has_epoch_astrometry"
JOIN = " FROM gaiadr4.gaia_source AS g JOIN gaiadr4.all_source_flags AS f ON g.source_id=f.source_id"
ELEMENTS = ("source_id,period,period_error,semi_major_axis,eccentricity,inclination,"
            "pos_ascending_node,arg_periastron,t_periastron,a_thiele_innes,b_thiele_innes,"
            "f_thiele_innes,g_thiele_innes,parallax,parallax_error")

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def read(path,**kw):
    return pd.read_csv(path, sep='\t' if path.suffix=='.tsv' else ',',dtype={'source_id':str,'transit_id':str},**kw)

def save(name,frame):
    frame.to_csv(DATA/(name+'.tsv'),sep='\t',index=False,float_format='%.17g',lineterminator='\n')

def band(g):
    if g<6:raise ValueError(g)
    return max(x for x in G_BINS if x<=g)

def frozen():
    h,name=(ROOT/'Plan.sha256').read_text().split()
    assert digest(ROOT/name)==h
    sources=json.loads((BASE/'sources.json').read_text())['files']
    parts=[]
    for origin,code in [('supp','two_s'),('main','oa_m')]:
        path=BASE/'raw'/(code+'.csv')
        assert digest(path)==sources['raw/'+path.name]['sha256']
        a=read(path)
        a=a[(a.solution_type=='OrbitalAlternative')&(a.period>=210)&(a.period<510)&(a.phot_g_mean_mag>=6)].copy()
        assert a.source_id.is_unique and a.source_id.str.isdecimal().all()
        a['band']=a.phot_g_mean_mag.map(band)
        a['center']=(a.period>=310)&(a.period<410)
        a['rank_hash']=a.source_id.map(lambda i:hashlib.sha256(('orbit28:'+i).encode('ascii')).hexdigest())
        a['run']=origin
        a['order']=a.groupby(['band','center']).rank_hash.rank(method='first').astype(int)
        a['selected']=(origin=='supp')|(a.order<=np.where(a.center,64,32))
        parts.append(a)
    pool=pd.concat(parts,ignore_index=True)
    a=pool[pool.selected].sort_values(['run','band','center','order']).copy()
    assert len(a)==576 and (a.run=='supp').sum()==96
    print('Selected catalog entries',len(a),'unique sources',a.source_id.nunique())
    return a,pool.groupby(['run','band','center']).agg(total=('source_id','size'),selected=('selected','sum')).reset_index()

def field_query(g):
    cap={6:40000000,9:5000000,12:1000000,15:500000,18:500000}[g]
    upper=' AND g.phot_g_mean_mag<%d'%(g+3) if g<18 else ''
    return ("SELECT TOP 96 "+COLUMNS+JOIN+" WHERE g.random_index<"+str(cap)+
            " AND g.phot_g_mean_mag>="+str(g)+upper+" AND f.has_epoch_astrometry='true' ORDER BY g.random_index")

def tapurl(q):
    return TAP+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=2000000,QUERY=q))

def epochs(ids):
    return DATALINK+urlencode(dict(ID=','.join(ids),RELEASE='Gaia DR4',RETRIEVAL_TYPE='EPOCH_ASTROMETRY',FORMAT='csv',DATA_STRUCTURE='DATAMODEL_GAIA'))

def queries(a):
    qs={f'group_{g}.csv':field_query(g) for g in G_BINS}
    for run,g in a.groupby('run'):
        suffix='_supp' if run=='supp' else ''
        ids=sorted(g.source_id.tolist())
        for j in range(0,len(ids),100):
            pred=' WHERE source_id IN ('+','.join(ids[j:j+100])+')'
            qs[f'{run}_elements_{j//100}.csv']=("SELECT "+ELEMENTS+" FROM gaiadr4.nss_two_body_orbit"+
                suffix+pred+" AND solution_type='OrbitalAlternative'")
            qs[f'{run}_metadata_{j//100}.csv']="SELECT "+COLUMNS+JOIN+pred.replace("WHERE source_id","WHERE g.source_id")
    return qs

def exclusion_ids():
    ids=set()
    for f in ['orb_ids','win_other','oa_m','two_s','multi_m','multi_s']:
        with (BASE/'raw'/(f+'.csv')).open() as stream:
            for row in csv.DictReader(stream):
                if any(row.get(p) and 210<=float(row[p])<510 for p in ('period','period2')):
                    ids.add(row['source_id'])
    assert len(ids)==529726,len(ids)
    return ids

def make():
    RAW.mkdir(exist_ok=True)
    DATA.mkdir(exist_ok=True)
    a,c=frozen()
    save('catalog_frame',c)
    save('sample',a[['source_id','run','band','period','center','phot_g_mean_mag','bp_rp','ecl_lat','order','rank_hash']])
    qs=queries(a)
    (DATA/'queries.json').write_text(json.dumps(qs,indent=2)+'\n')
    by_id=sorted(set(a.source_id))
    files={f:tapurl(q) for f,q in qs.items()}
    files.update({f'orbit_{j//12:02d}.raw':epochs(by_id[j:j+12]) for j in range(0,len(by_id),12)})
    (RAW/'urls.json').write_text(json.dumps(files,indent=2)+'\n')
    print(c.to_string(index=False))

if __name__=='__main__':make()
