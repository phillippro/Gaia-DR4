"""Select explicitly tagged single-transit community objects from ExoFOP-TESS.
Run python extract_ctoi.py for the saved slice or --refresh to fetch current tables.
"""
from pathlib import Path
import sys
import pandas as pd
import requests
from io import BytesIO
ctoi_url='https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv'
toi_url='https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=select+*+from+toi&format=csv'
def data(url,f):
    if Path(f).exists() and '--refresh' not in sys.argv: return f
    r=requests.get(url,timeout=150);r.raise_for_status();return BytesIO(r.content)
def screen():
    x=pd.read_csv(data(ctoi_url,'ctois.csv'),dtype={'CTOI':str,'Promoted to TOI':str},encoding_errors='replace')
    y=pd.read_csv(data(toi_url,'tois2.csv'),dtype={'toi':str})
    sel=x['Discovery Data Source'].eq('TESS') & x['Period (days)'].fillna(0).eq(0) & x.Notes.str.contains(r'single[ -]?transit|mono[ -]?transit',case=False,na=False)
    c=x.loc[sel,['CTOI','TIC ID','RA','Dec','Transit Epoch (BJD)','Transit Epoch (BJD) err','Duration (hrs)','Duration (hrs) Error','Depth ppm','Depth ppm Error','User Disposition','TFOPWG Disposition','Promoted to TOI','Notes','CTOI lastmod','TESS Mag','PM RA (mas/yr)','PM Dec (mas/yr)']].copy()
    c.columns=['ctoi','tic','ra','dec','t1_bjd','t1_err_d','duration_h','duration_err_h','depth_ppm','depth_err_ppm','user_disp','tfop_disp','toi','tag','updated','tmag','pmra','pmdec']
    c['has_toi_on_star']=c.tic.isin(y.tid)
    c['other_periodic_ctoi']=c.tic.isin(x.loc[x['Period (days)'].gt(0),'TIC ID'])
    c=c.merge(y[['toi','pl_orbper','tfopwg_disp']],how='left',on='toi',validate='m:1')
    c.to_csv('ctoi_slice.csv',index=False)
def run():
    c=pd.read_csv('ctoi_slice.csv',dtype={'ctoi':str,'toi':str})
    c['exclude']=''
    def reject(mask,why): c.loc[mask & c.exclude.eq(''),'exclude']=why
    reject(~c.t1_bjd.between(2458324,2461398),'invalid_epoch')
    reject(~c.user_disp.eq('PC') | c.tfop_disp.fillna('PC').ne('PC') | c.tfopwg_disp.fillna('PC').ne('PC'),'non_PC_disposition')
    reject(c.pl_orbper.gt(0),'positive_TOI_period')
    reject(c.has_toi_on_star & c.toi.isna() | c.other_periodic_ctoi,'additional_catalog_signal')
    reject(c.tic.isin([167661160,206361691,267542728,270371513,303586471,420645189,7422496]),'Eisner_table1_dagger')
    reject(c.tag.str.contains('additional partial transit|another transit in|possible second event|secondary transit|additional transit in K2|WD single transit|background event',case=False),'complex_annotation')
    reject(c.duration_h.isna(),'no_duration')
    reject(~c.duration_h.between(0.5,30),'duration_outside_0.5_30h')
    reject(~c.depth_ppm.between(1,30000),'depth_outside_1_30000ppm')
    c['depth_ppt']=c.depth_ppm.div(1000).round(8)
    c['t2_bjd']=''
    c['source']='ExoFOP CTOI'
    c['notes']='CTOI '+c.ctoi+c.toi.fillna('').map(lambda x:' / TOI '+x if x else '')+' | '+c.tag.str.replace(r'\s+',' ',regex=True).str.strip()
    c.to_csv('ctoi_audit.csv',index=False)
    print(c.exclude.value_counts())
    q=c[c.exclude.eq('')].copy()
    assert q.ra.between(0,360).all() and q.dec.between(-90,90).all() and q.ctoi.is_unique
    assert q.groupby('tic').t1_bjd.apply(lambda s:s.sort_values().diff().dropna().gt(.5).all()).all()
    print('signals:',len(q),'stars:',q.tic.nunique(),'TOIs:',q.toi.notna().sum(),'T1 min max:',q.t1_bjd.min(),q.t1_bjd.max(),'depth ppm min max:',q.depth_ppm.min(),q.depth_ppm.max())
    q[['tic','ra','dec','t1_bjd','t2_bjd','duration_h','depth_ppt','source','notes']].to_csv('candidates.csv',index=False)
if __name__=='__main__':
    if '--refresh' in sys.argv or not Path('ctoi_slice.csv').exists(): screen()
    run()
