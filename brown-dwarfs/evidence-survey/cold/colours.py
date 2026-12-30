"""Compile uncrowded field benchmarks and direct photometry of the four pairs.

The empirical mapping translates model log L to absolute magnitudes. It
is deliberately trained outside the search list. Treat it as a sensitivity
test, including scatter and single-object selection biases.
"""
from select_list import *
import json,hashlib,math
ROOT=S.parent/'moons'/'observed'
COL=P/'bol';COL.mkdir(exist_ok=True)
KEYS=['w04','w09','w12','w21']
def ucs(label):
    p=ROOT/('ucs_'+label+'.csv')
    meta=json.loads(p.with_suffix('.json').read_text())
    assert hashlib.sha256(p.read_bytes()).hexdigest()==meta['sha256']
    rows=rd(p);assert len(rows)==meta['rows']
    assert len(rows)==len(set(r['name']for r in rows))
    return {r['name']:r for r in rows}
def num(x):
    try:return float(x)
    except:return math.nan
def zero(p):return 5.*math.log10(p/100.)
def parse():
    src=ucs('main');f=ucs('fundamentalproperties')
    t=rd(P/'targets.csv')
    avoid={r[k]for r in t for k in ('a_dr3','b_dr3')}
    avoid|={r[v]for g in ('overview_55','overview_blended')for r in rd(S/'results'/(g+'.csv')) for v in ('A_id','B_id')}
    items=[]
    for name,x in f.items():
        if name not in src:continue
        r=src[name]
        if r['age_category']not in ('Field','FLD-G') or r['has_higher_mass_companion']!='N':continue
        if any(r[k]!='N'for k in ('multiplesystem_unresolved_in_this_table','multiplesystem_resolved_in_this_table','youth_evidence')):continue
        if x['lbol_flag']!='FALSE' or r['flags_Gaia']!='null':continue
        if r['sourceID_Gaia_DR3']in avoid:continue
        pl=num(x['plx_formula']);e=num(x['plxerr_formula'])
        if not pl>10.*e:continue
        if not num(x['log_lbol_lsun_err'])<.12:continue
        if num(r['RUWE_Gaia'])>1.4:continue
        q=dict(name=name,gaia=r['sourceID_Gaia_DR3'],logL=x['log_lbol_lsun'],err=x['log_lbol_lsun_err'],pi=pl,sptype=x['sptnum_formula'])
        for key,j,s in [('G','G_Gaia','Gerr_Gaia'),('RP','RP_Gaia','RPerr_Gaia'),('K','Ks_2MASS','Kserr_2MASS'),('J','J_2MASS','Jerr_2MASS'),('W1','W1','W1err'),('W2','W2','W2err')]:
            q[key]=num(x[j])+zero(pl) if num(x[s])<.15 else math.nan
        items.append(q)
    save(COL/'field.csv',items)
    gp={r['source_id']:r for r in rd(D/'gaia.csv')}
    tm={r['source_id']:r for r in rd(D/'infrared.csv')}
    ref={r['sourceID_Gaia_DR3']:r for r in src.values()}
    out=[]
    for z in t:
        k=z['key']
        if k not in KEYS:continue
        i=z['b_dr3'];g=gp[z['b_id']];y=tm[i];r=ref[i];x=f.get(r['name'],{})
        pi=float(z['plx_A']);m=zero(pi)
        assert y['ph_qual']=='AAA'and y['number_of_mates']=='0'
        assert abs(num(y['ks_m'])-num(r['Ks_2MASS']))<.02
        age0,age1={'w04':(.3,10.),'w09':(.5,6.8),'w12':(1.,7.),'w21':(.2,10.)}[k]
        b=num(x.get('log_lbol_lsun'))+2.*math.log10(num(x.get('plx_formula'))/pi)
        err=math.hypot(num(x.get('log_lbol_lsun_err')),2.*float(gp[z['a_id']]['parallax_error'])/(math.log(10.)*pi))
        obs=dict(key=k,id=z['b_id'],id3=i,name=r['name'],age=r['age_distribution_gyr_formula'],lo=age0,hi=age1,
            k_literal=int(k!='w09'),G=float(g['phot_g_mean_mag'])+m,RP=float(g['phot_rp_mean_mag'])+m,pi=pi,
            G3=num(r['G_Gaia'])+m,K=float(y['ks_m'])+m,J=float(y['j_m'])+m,H=float(y['h_m'])+m,
            eK=float(y['ks_msigcom']),eJ=float(y['j_msigcom']),W1=num(r['W1'])+m,W2=num(r['W2'])+m,
            logL=b,eL=err,oldlogL=x.get('log_lbol_lsun',''),t=x.get('teff_evo',''),old_single=x.get('mass_evo',''),
            oldsingle_sd=x.get('mass_evo_err',''),sep_arcsec=z['sep'])
        out.append(obs)
    assert len(out)==4
    save(COL/'obs.csv',out)
    print(len(items),len(out))
    for lab in ('G','K','J','W1','W2'):
        vals=[num(x['logL'])for x in items if math.isfinite(x[lab])]
        print(lab,len(vals),min(vals),max(vals))
if __name__=='__main__':parse()
