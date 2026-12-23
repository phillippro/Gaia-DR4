"""Build compact stellar cross-references. Supply --cache DIR to reuse or store survey replies."""
import argparse
import io
import time
from pathlib import Path
import pandas as pd
import numpy as np
import requests
from astropy.coordinates import SkyCoord
import astropy.units as u

P = Path(__file__).resolve().parent
R = P.parent.parent
a = pd.read_csv(R / "results/priority_rv.csv")
x = pd.read_csv(R / "parent.csv").set_index("source_id").loc[a.source_id].reset_index()
gea = "https://gea.esac.esa.int/tap-server/tap/sync"
viz = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
sids = ",".join(map(str,a.source_id))

def pos(b,epoch):
    return (b.ra+b.pmra*(epoch-2017.5)/(3.6e6*np.cos(np.deg2rad(b.dec))),
            b.dec+b.pmdec*(epoch-2017.5)/3.6e6)

def nearby(epoch, radius=120):
    return " OR ".join(f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.10f},{dec:.10f},{radius/3600:.9f}))"
                      for ra,dec in [pos(b,epoch) for b in x.itertuples()])

def get(url, params, cache, key):
    path = cache / key if cache else None
    if path and path.exists():
        return path.read_text(encoding='utf-8')
    for attempt in range(3):
        try:
            r = requests.get(url, params=params, timeout=70)
            r.raise_for_status()
            if not r.text or '<html' in r.text[:500]:
                raise RuntimeError(f"Missing result for {key}")
            if path:
                path.write_text(r.text,encoding='utf-8')
            return r.text
        except requests.RequestException:
            if attempt == 2:
                raise
            time.sleep(2**attempt)

def tap(query, cache, key):
    raw = get(gea, dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query,MAXREC=10000),cache,key)
    t = pd.read_csv(io.StringIO(raw))
    assert 0 < len(t) < 10000 and t.source_id.is_unique
    return t

def astro(cache):
    cmd3 = ("SELECT source_id,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,bp_rp,ruwe,"
            "non_single_star,duplicated_source,ipd_frac_multi_peak,radial_velocity,radial_velocity_error,"
            "rv_nb_transits,rv_chisq_pvalue,rv_amplitude_robust,phot_variable_flag,teff_gspphot,logg_gspphot,"
            "mh_gspphot FROM gaiadr3.gaia_source WHERE ") + nearby(2016)
    cmd4 = ("SELECT source_id,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,bp_rp "
            "FROM gaiadr4.gaia_source WHERE ") + nearby(2017.5)
    c3 = tap(cmd3,cache,"stellar_dr3.csv")
    c4 = tap(cmd4,cache,"stellar_dr4.csv")
    apo = tap(f"SELECT source_id,classprob_dsc_combmod_binarystar,classprob_dsc_specmod_binarystar,teff_gspspec,logg_gspspec,mh_gspspec FROM gaiadr3.astrophysical_parameters WHERE source_id IN ({sids})",cache,"dr3id.csv")
    return c3,c4,apo

def vfields(b, tag, cat, cols, cache):
    ra, dec = pos(b,2000.)
    params = {'-source':cat,'-out.all':'1','-c':f"{ra:.8f} {dec:+.8f}",'-c.rs':8,'-out.max':20}
    raw = get(viz,params,cache,f'stellar_{tag}{b.hip}.txt')
    d = pd.read_csv(io.StringIO(raw),sep='\t',comment='#',dtype=str).iloc[2:].fillna('')
    d = d.apply(lambda z:z.str.strip())
    n = len(d)
    assert n < 20
    if tag in ('TIC','B'):
        d = d[d.HIP == str(b.hip)]
    elif tag == 'G':
        d = d[d.Source == str(b.source_id)]
    elif tag == '2M':
        d = d[d._r.astype(float)<.6]
    assert len(d) == 1, (tag,b.hip,len(d))
    if tag == '2M':
        d = d.assign(count_8as=n)
        cols += ' count_8as'
    prefix = {'B':'HIP' ,'G':'DR3_AP','TIC':'TIC','2M':'2MASS'}[tag]
    return {prefix+'_'+k:d.iloc[0][k] for k in cols.split()}

def build(cache):
    if cache:
        cache.mkdir(exist_ok=True,parents=True)
    c3,c4,apo = astro(cache)
    dr4rvs = {}
    for tbl, cols in [('all_source_rvs', 'rv_assumed_sb2 fraction_double_lined rv_nb_transits rv_nb_deblended_transits rv_uwe_robust rv_chisq_pvalue rv_mean_of_errors_robust radial_velocity_single radial_velocity_single_error scan_angle_signal_significance scan_angle_signal_amplitude vbroad vbroad_is_valid'),
                      ('ap_rvs', 'teff_gspspec_calib logg_gspspec_calib mh_gspspec_calib')]:
        d = tap(f"SELECT * FROM gaiadr4.{tbl} WHERE source_id IN ({sids})",cache,tbl+'.csv')
        dr4rvs[tbl] = d.set_index("source_id")[cols.split()]
    rows,stars = [],[]
    for b in x.itertuples():
        s = dict(hip=b.hip,source_id=b.source_id)
        for label,df,epoch in [('DR3',c3,2016),('DR4',c4,2017.5)]:
            ra,dec = pos(b,epoch)
            coord = SkyCoord(ra*u.deg,dec*u.deg)
            sep = coord.separation(SkyCoord(df.ra.to_numpy()*u.deg,df.dec.to_numpy()*u.deg)).arcsec
            d = df.assign(sep=sep).sort_values("sep")
            assert d.source_id.iloc[0] == b.source_id and d.sep.iloc[0] < .1
            if label=='DR3':
                for key in 'ruwe non_single_star duplicated_source ipd_frac_multi_peak radial_velocity radial_velocity_error rv_nb_transits rv_chisq_pvalue rv_amplitude_robust phot_variable_flag'.split():
                    s['DR3_'+key] = d.iloc[0][key]
            f = d[(d.source_id!=b.source_id)&(d.sep<120)].copy()
            f['dp'] = f.parallax-b.parallax
            f['dm'] = np.hypot(f.pmra-b.pmra,f.pmdec-b.pmdec)
            candidates = f[(abs(f.dp)<5)&(f.dm<15)]
            rows.append(dict(hip=b.hip,release=label,source_id=b.source_id,match_arcsec=d.sep.iloc[0],
                other_120as=len(f),complete_pm_plx=f[['dp','dm']].notna().all(axis=1).sum(),
                close_pm_plx=len(candidates),closest_arcsec=f.sep.iloc[0],closest_G=f.phot_g_mean_mag.iloc[0],
                closest_id=f.source_id.iloc[0],closest_dplx_mas=f.dp.iloc[0],closest_dpm_masyr=f.dm.iloc[0]))
        for key,v in apo.set_index('source_id').loc[b.source_id].items():
            s['DR3_'+key] = v
        for tab in dr4rvs.values():
            s.update({'DR4_'+k:v for k,v in tab.loc[b.source_id].items()})
        for tag,cat,keys in [('B','I/239/hip_main','HD SpType HvarType MultFlag Ncomp B-V e_B-V'),
                             ('TIC','IV/39/tic82','_r TIC 2MASS Bmag Vmag Teff s_Teff r_Teff Mass s_Mass Lum s_Lum Rad s_Rad E(B-V)'),
                             ('2M','II/246/out','_r 2MASS Jmag Hmag Kmag e_Kmag Qflg Cflg Date prox'),
                             ('G','I/355/paramp','Mass-Flame b_Mass-Flame B_Mass-Flame Pbin Pbin-S')]:
            s.update(vfields(b,tag,cat,keys,cache))
        assert s['TIC_2MASS']==s['2MASS_2MASS']
        assert abs(float(s['DR3_AP_Pbin'])-s['DR3_classprob_dsc_combmod_binarystar'])<1.e-7
        stars.append(s)
    pd.DataFrame(stars).to_csv(P/'xref.csv',index=False)
    pd.DataFrame(rows).to_csv(P/'neighbours.csv',index=False,float_format='%.7g')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache',type=Path)
    build(parser.parse_args().cache)
