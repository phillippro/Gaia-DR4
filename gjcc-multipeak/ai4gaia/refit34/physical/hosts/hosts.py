"""Independent stellar-scale comparisons for the two AI4Gaia RV targets.
Run from this directory. Only requests and NumPy are required.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import math
import time
import numpy as np
import requests

IDS = ['3675257498632709248', '1956818887114347904']
TAP = 'https://gea.esac.esa.int/tap-server/tap/sync'
SDSS = 'https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch'
MAMAJEK = 'https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt'
SHA = '1de2edeec17bb3346e0e4e70b999de5ee29947df38474e64cddb7cfacc164b7f'
MGRID = [0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0,1.1,1.2,1.3,1.4,1.5,1.6,1.65]

def get(cache,name,url,params):
    f=cache/name
    if not f.exists():
        for i in range(3):
            try:
                a=requests.get(url,params=params,timeout=100)
                a.raise_for_status()
                assert not a.text.lstrip().startswith('<')
                f.write_bytes(a.content)
                break
            except (requests.RequestException,AssertionError):
                if i==2:raise
                time.sleep(i+2)
    return f.read_bytes()

def archive(cache,table):
    q='SELECT * FROM gaiadr4.'+table+' WHERE source_id IN ('+','.join(IDS)+')'
    b=get(cache,table+'.csv',TAP,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,MAXREC=5000))
    rows=list(csv.DictReader(b.decode().splitlines()))
    assert len(rows)==(1 if table=='nss_masses' else 2)
    lookup={s['source_id']:s for s in rows}
    assert set(lookup)==set(IDS[:len(rows)])
    return lookup

def dwarfs(cache):
    raw=get(cache,'mamajek.txt',MAMAJEK,{})
    if hashlib.sha256(raw).hexdigest()!=SHA:raise ValueError("Dwarf reference has changed. Check columns before reusing.")
    grid=[]
    header=False
    for line in raw.decode().splitlines():
        s=line.split()
        if s and s[0]=='#SpT' and len(s)==32:
            if header:break
            assert s[13]=='M_G' and s[30]=='Msun'
            header=True
            continue
        if not header or len(s)!=32:continue
        try:m,g=float(s[30]),float(s[13])
        except ValueError:continue
        if .07<m<2.1:grid.append((m,g))
    grid=np.array(sorted(grid))
    assert grid[0,0]<min(MGRID) and grid[-1,0]>max(MGRID)
    return np.interp(MGRID,grid[:,0],grid[:,1])

def save(path,rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
        w.writeheader();w.writerows(rows)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache',type=Path,default=Path('downloads'))
    parser.add_argument('--out',type=Path,default=Path('.'))
    args=parser.parse_args()
    args.cache.mkdir(parents=True,exist_ok=True);args.out.mkdir(parents=True,exist_ok=True)
    tables={t:archive(args.cache,t) for t in ['gaia_source','ap_xp','ap_rvs','nss_masses','all_source_rvs']}
    q="select * from aspcapStar where apogee_id='2M12435260-0831484'"
    b=get(args.cache,'apo.csv',SDSS,dict(cmd=q,format='csv'))
    apo,=list(csv.DictReader([s for s in b.decode().splitlines() if not s.startswith('#')]))
    assert apo['apogee_id']=='2M12435260-0831484'
    mg=dwarfs(args.cache)
    hosts=[];light=[]
    for sid in IDS:
        row={'source_id':sid}
        for table,keys in [
            ('gaia_source','phot_g_mean_mag bp_rp parallax parallax_error tentative_parallax_bias ag phot_variable_flag'),
            ('ap_xp','teff_gspphot logg_gspphot mh_gspphot mass_flame mass_flame_lower mass_flame_upper flags_flame age_flame radius_flame lum_flame evolstage_flame'),
            ('ap_rvs','teff_gspspec_calib logg_gspspec_calib mh_gspspec_calib mass_flame_spec mass_flame_spec_lower mass_flame_spec_upper flags_flame_spec age_flame_spec radius_flame_spec lum_flame_spec evolstage_flame_spec'),
            ('all_source_rvs','fraction_double_lined rv_nb_transits rv_chisq_pvalue rv_std_dev rv_amplitude_robust vbroad vbroad_error grvs_mag rvs_spec_sig_to_noise'),
            ('nss_masses','m1 m1_lower m1_upper m2 m2_lower m2_upper combination_method m1_ref flag')]:
            for k in keys.split():
                row[('nss_' if table=='nss_masses' else '')+k]=tables[table].get(sid,{}).get(k,'')
        for k in ['apogee_id','teff','teff_err','logg','logg_err','logg_flag','m_h','m_h_err','aspcapflag']:
            row['sdss_'+k]=apo[k] if sid==IDS[0] else ''
        plx=float(row['parallax'])-float(row['tentative_parallax_bias'])
        g=float(row['phot_g_mean_mag'])-float(row['ag'])-10+5*math.log10(plx)
        row['M_G_system']=round(g,6)
        row['spectro_gravity_mass']=round(10**(float(row['logg_gspspec_calib'])-4.438)*float(row['radius_flame_spec'])**2,6)
        hosts.append(row)
        for m,mag in zip(MGRID,mg):
            fraction=10**(.4*(g-mag))
            light.append(dict(source_id=sid,m2_msun=m,M_G_ms=round(mag,5),
              beta_G=round(fraction,9),flux_ratio_G=round(fraction/(1-fraction),9),
              below_XP_mass=int(m<float(row['mass_flame'])),below_spec_mass=int(m<float(row['mass_flame_spec']))))
    save(args.out/'host_comparison.csv',hosts)
    save(args.out/'dwarf_light.csv',light)
    print([(x['source_id'],x['mass_flame_spec'],x['M_G_system']) for x in hosts])

if __name__=='__main__':main()
