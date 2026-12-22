"""Gaia host parameters and main-sequence G flux ratios for the new field injections.
Stellar properties are conditional estimates. Catalog masses are NOT truth labels.
"""
from pathlib import Path
import numpy as np
import csv,json,math,argparse,bisect
from collections import Counter
D=Path(__file__).resolve().parent
massgrid,MGgrid,colgrid=np.loadtxt(D/'dwarf_G.csv',delimiter=',',skiprows=1,unpack=True)
# Invert monotonic magnitude relation; average log masses across PAVA plateaus.
mags,npindex=np.unique(MGgrid,return_inverse=True)
log_mass=np.bincount(npindex,weights=np.log(massgrid))/np.bincount(npindex)
mean_col=np.bincount(npindex,weights=colgrid)/np.bincount(npindex)
def abs_G(m2_msun):
    """Empirical absolute G for late B to M dwarf. Infinite G below 0.078 solar, NaN above 2.75."""
    x=np.asarray(m2_msun,dtype=float)
    mg=np.interp(np.log(np.maximum(x,1e-99)),np.log(massgrid),MGgrid,right=np.nan)
    return np.where(x<0,np.nan,np.where(x<massgrid[0],np.inf,mg))
def flux_ratio(m2_msun,M_G):
    """G-band F2/F1. Mass in solar units, M_G=host absolute G. Same extinction assumed."""
    return np.power(10.,-.4*(abs_G(m2_msun)-np.asarray(M_G,float)))
def a_photocentre(m1_msun,m2_msun,P_days,parallax_mas,light_ratio=0.):
    """Photocentric semimajor axis in mas from an unresolved two-body Kepler orbit."""
    m1,m2,p,plx,r=np.broadcast_arrays(*[np.asarray(q,float) for q in (m1_msun,m2_msun,P_days,parallax_mas,light_ratio)])
    mt=m1+m2
    return np.cbrt(mt*(p/365.25)**2)*plx*np.abs(m2/mt-r/(1+r))
def number(r,k):
    try:v=float(r[k])
    except (TypeError,ValueError,KeyError):return np.nan
    return v if np.isfinite(v) else np.nan
def flagged(x):return str(x).lower().strip() in ('1','true','t','yes')
def estimate(metadata,flame=None):
    r=metadata
    def f(k):return number(r,k)
    g=f('phot_g_mean_mag');raw=f('parallax');err=f('parallax_error')
    bias=f('tentative_parallax_bias');zp=np.isfinite(bias)
    plx=raw-bias if zp else raw
    snr=plx/err if err>0. else np.nan
    photdist=f('distance_gspphot')
    if snr>=5 and plx>0:
        pc=1000/plx;distance_source='parallax_corrected' if zp else 'parallax_no_bias'
    elif 0<photdist<99500:
        pc=photdist;distance_source='gspphot'
    else:
        pc=np.nan;distance_source='unavailable'
    ag=f('ag');eb=f('ebpminrp')
    mg=g-5*np.log10(pc/10.)-(max(0,ag) if np.isfinite(ag) else 0.)
    col=f('bp_rp')-(max(0,eb) if np.isfinite(eb) else 0.)
    # Dwarf-compatible locus restricted to avoid extrapolation at the M8 colour turnover.
    cmd_offset=col-np.interp(mg,mags,mean_col,left=np.nan,right=np.nan)
    cmd=bool(0.515<=mg<=14.72 and abs(cmd_offset)<=.30 and (not np.isfinite(f('logg')) or f('logg')>=3.9))
    dwarf_m=float(np.exp(np.interp(mg,mags,log_mass))) if cmd else np.nan
    reliable_input=not any(flagged(r.get(q)) for q in ['unreliable_astrometry','unreliable_g_photometry'])
    if np.isfinite(f('classprob_dsc_combmod_star')) and f('classprob_dsc_combmod_star')<.5:reliable_input=False
    if flame is None:flame={}
    m,lo,hi=[number(flame,k) for k in ['mass_flame','mass_flame_lower','mass_flame_upper']]
    frac=(hi-lo)/(2*m) if m>0 and 0<lo<=m<=hi else np.nan
    flags=str(flame.get('flags_flame') or '').strip()
    if np.isfinite(m) and m>0:
        method='FLAME';m1=m
        quality='preferred' if (frac<=.2 and len(flags)==4 and flags[0] in ('0','1') and flags[1]=='0') else 'flame_caution'
    elif cmd:
        method='dwarf_G';m1=dwarf_m;quality='dwarf_proxy'
    else:
        method='unavailable';m1=np.nan;quality='unavailable'
    valid=bool(m1>0 and pc>0 and np.isfinite(mg))
    strict=bool(valid and reliable_input and snr>=10 and zp and quality=='preferred' and np.isfinite(ag))
    return dict(m1_msun=m1,distance_pc=pc,parallax_mas=1000/pc,M_G=mg,method=method,valid=valid,
        mass_quality=quality,preferred=strict,survey_quality_ok=bool(reliable_input),distance_source=distance_source,
        plx_snr=snr,ag_available=bool(np.isfinite(ag)),cmd_compatible=cmd,cmd_dcolor=cmd_offset,dwarf_msun=dwarf_m,
        m16_msun=lo,m84_msun=hi,flame_rel_halfwidth=frac,flags_flame=flags,
        evolstage_flame=number(flame,'evolstage_flame'),tap_status=flame.get('tap_status','not_queried'))
def load_tap():
    from fetch import collect
    ap,complete=collect()
    return {k:dict(ap.get(k,{}),tap_status='ap_xp' if k in ap else 'no_ap_xp') for k in complete}
def readrows(fn):return list(csv.DictReader(Path(fn).open()))
def report(folder,out=D/'hosts.csv'):
    rr=readrows(folder/'selection.csv');tt=load_tap();st={r['source_id']:r for r in readrows(folder/'status.csv')}
    rows=[]
    for r in rr:
        sid=r['source_id'];g=number(r,'phot_g_mean_mag')
        t=st.get(sid,{})
        usable=bool(number(t,'n_usable')>=30 and number(t,'span_yr')>=1)
        z=estimate(r,tt.get(sid))
        rows.append(dict(source_id=sid,region=r['region'],G=g,g_bin=bisect.bisect_right([12.,14.,15.],g),random_index=r['random_index'],
                         usable=usable,**z))
    assert len({r['source_id'] for r in rows})==len(rr)
    tmp=out.with_suffix('.working')
    with tmp.open('w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    tmp.replace(out)
    for i in range(4):
        g=[r for r in rows if r['g_bin']==i and r['usable']]
        print(i,len(g),'query done',sum(r['tap_status']!='not_queried' for r in g),'valid',sum(r['valid'] for r in g),'preferred',sum(r['preferred'] for r in g),dict(Counter(r['method'] for r in g)))
    return rows
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('input',type=Path);p.add_argument('--out',type=Path,default=D/'hosts.csv')
    args=p.parse_args();report(args.input,args.out)
