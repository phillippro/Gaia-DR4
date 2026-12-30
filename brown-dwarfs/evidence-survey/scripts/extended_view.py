"""Gaia pair extension. Preserve component identities across releases,
sample diagnostics, conditional priors and injection metrics separately.
"""
from robust_summary import *
from collections import Counter
import hashlib,json,math
import paired_view as paired
E=D/'extended'
reject={'j0429','lsr','j0428'}
nss={'j1743','den2200','v478'}
T=read(E/'targets.csv')
def nominal(key):
    return key+('-all-angle' if key in reject else '-nss' if key in nss else '')
def value(z,k):return float(z.get(k,'') or 'nan')
def column(r,name,pre=''):return {pre+k:r[k] for k in name.split() if k in r}
def unique(g,k):
    q={r[k]:r for r in g}
    assert len(q)==len(g)
    return q
def provenance():
    # Verify archived UCDC and keep only the entries used. The Gaia DR3
    # neighbourhood distinguishes the B component even for changed IDs.
    root=D.parent/'moons'/'observed';p=root/'ucdc.csv'
    info=json.load((root/'ucdc.json').open())
    assert hashlib.sha256(p.read_bytes()).hexdigest()==info['sha256']
    ucdc={x['source_id']:x for x in read(p) if x['source_id']}
    gaia=unique(read(E/'data'/'gaia.csv'),'source_id')
    temp=unique(read(E/'data'/'temps.csv'),'source_id')
    gaialink=group(read(E/'data'/'aliases.csv'),'source_id')
    spur=unique(read(E/'data'/'spurious.csv'),'source_id')
    assert len(gaia)==len(spur)==28
    sources=[];clean=[];scans=[];urows=[]
    for r in T:
        key=r['key'];data=read(E/'input'/(key+'.csv'))
        count=Counter((x['body'],x['mode']) for x in data)
        d=dict(key=key,name=r['name'],case=nominal(key),usable=int(key not in reject))
        for k in 'AB':
            sid=r[k.lower()+'_id']
            g=gaia[sid];v=temp.get(sid,{})
            rel=[x for x in gaialink[sid,] if x['probable_match']=='true']
            c=rel[0] if len(rel)==1 else {}
            u=ucdc.get(sid,ucdc.get(c.get('dr3_source_id',''),{}))
            if u:urows.append(u)
            q=spur[sid]
            visits=[x for x in data if x['body']==k and x['mode']=='standard']
            assert all(v['source_id']==sid for v in visits)
            assert len({v['transit_id'] for v in visits})==len(visits)
            i=dict(column(d,'key name case usable'),body=k,id=sid,previous=c.get('dr3_source_id',''),near_arcsec=value(c,'angular_distance')*.001,
                tmass=c.get('original_ext_source_id',''),matches=len(rel),ucdc_id=u.get('source_id',''),
                ucdc_name=u.get('discovery_name',''),opt=u.get('sptopt',''),nir=u.get('sptnir',''),
                **column(g,'ra dec parallax parallax_error pmra pmdec phot_g_mean_mag ruwe unreliable_astrometry ipd_frac_multi_peak'),
                **column(v,'teff_espucd teff_espucd_uncertainty flags_espucd'),
                **{z:count[k,z] for z in ['standard','strict','agis','all','median']})
            sources.append(i)
            for m in ['standard','strict','agis','all']:d[k+'_'+m]=i[m]
            for m in ['opt','nir','ucdc_name','tmass','parallax','parallax_error','teff_espucd','teff_espucd_uncertainty','ruwe','id']:d[k+'_'+m]=i.get(m,'')
            f=value(q,'astro_circ_freq');dx=value(q,'astro_circ_scanangle_freq_offset')
            scans.append(dict(key=key,body=k,id=sid,P=1/f if f>0 else '',P_angle=1/(f+dx) if f+dx>0 else '',
                **column(q,'astro_n_obs astro_circ_freq_fap astro_circ_scanangle_freq_fap astro_scanangle_sig35 phot_g_corr_ipd phot_g_scanangle_sig24')))
        assert (min(d['A_standard'],d['B_standard'])<20)==(key in reject)
        d.update(mass_basis='broad dynamical' if r['group']=='close' else 'fiducial',massA=r['fiducial_A_solar'],
            massB=r['fiducial_B_jupiter'],separation=r['sep'],note=r['note'],reference=r['reference'])
        clean.append(d)
    assert len({r['id'] for r in sources})==28
    assert len([r for r in sources if r['body']=='B' and r['ucdc_id']])==10
    assert sum(int(r['standard']) for r in sources)==1878
    summary('extended_sources',sources);summary('extended_ucdc',urows);summary('extended_spurious',scans)
    summary('extended_catalog',clean)
    return clean
def validation():
    out=[]
    for t in ['pi','pi2','pi3','local','mac2']:
        q=read(E/('check_'+t+'.csv'))
        info=dict(run=t,n=sum(map(int,floats(q,'n'))),options=len(q)//4)
        for k in 'max_diff chi gauss fit draw aux corr vel prior score'.split():
            info[k]=max(floats(q,k))
        assert info['max_diff']<5.e-5 and info['score']<1.e-6
        out.append(info)
    summary('extended_validation',out)
def geometry():
    p=stack('extended/geometry/null_*.csv');b=stack('extended/geometry/bands_*.csv')
    z=stack('extended/geometry/limits_*.csv')
    assert len(p)==36*4 and len(b)==36*18 and max(floats(p,'err'))<1.e-5
    assert {x['key'] for x in p}=={t['key'] for t in T}-reject
    summary('extended_nulls',p);summary('extended_recovery',b);summary('extended_amplitudes',z)
    curves=group(b,'key setting')
    out=[]
    for (k,t),r in sorted(group(p,'key setting').items()):
        assert len(r)==4 and len(curves[k,t])==18
        x=unique(r,'law');s=x['normal']
        cb=max(floats(r,'B99'));ca=max(value(x[u],'any99') for u in ('normal','sign','block3'))
        assert all(abs(value(g,'b_threshold')-cb)<1.e-7 and abs(value(g,'threshold')-ca)<1.e-7 for g in curves[k,t])
        a=dict(key=k,setting=t,**column(s,'PA PB dA dB nA nB jA jB err pi MA MB'),
               Bcut=cb,both_cut=ca,above=int(value(s,'dB')>cb),p_both=s['p_B'])
        for name,r0 in x.items():a['p_'+name]=r0['p_Bonly']
        for g in curves[k,t]:
            if value(g,'q')!=.1:continue
            w=str(int(value(g,'lo')))
            for field in 'site period planet planet_period sign_period wrong_A wrong_B'.split():a[field+'_'+w]=g[field]
        out.append(a)
    summary('extended_search',out)
    return unique([r for r in out if r['setting']=='shared'],'key')
def bound():
    rows=stack('extended/geometry/bound1_*.csv')+stack('paired/geometry/bound1_*.csv')
    if not rows:return
    other=stack('extended/geometry/bound2_*.csv')+stack('paired/geometry/bound2_*.csv')
    mix=group(rows,'sample key setting source body');out=[]
    refined=group(other,'sample key setting source body')
    assert refined.keys()<=mix.keys()
    for key,g in sorted(mix.items()):
        assert len(g)==1
        row=g[0];assert value(row,'point_projection')>0
        assert value(row,'point_gain')<=value(row,'maximum_gain')+1.e-5
        assert value(row,'sample_peak')<value(row,'interval_gain')+1.e-7
        if key in refined:
            high,=refined[key]
            assert all(abs(float(row[c])-float(high[c]))<1.e-6 for c in ['period','Plo','Phi','delta','alpha'])
            for form in ['point','interval']:
                if float(high[form+'_gain'])<=float(row[form+'_gain']):
                    source=high;rule='interpolation'
                else:source=row;rule='first_derivatives'
                row[form+'_rule']=rule
                for r in ('projection','grid','gap','gain','qmin','cannot','need_MJ'):
                    col=form+'_'+r
                    row[col]=source[col]
            row.update(n_a='',n_e='',n_f='',linear_a=g[0]['n_a'] if g[0]['n_a'] else 128,
                linear_e=40,linear_f=12,quadratic_a=high['n_a'],quadratic_e=high['n_e'],quadratic_f=high['n_f'])
        assert value(row,'sample_peak')<value(row,'interval_gain')+1.e-7
        out.append(row)
    summary('pair_amplitude_bounds',out)
    summary('pair_primary_bounds',[r for r in out if r['setting'] in ['shared','common'] and r['source']=='max'])
def main():
    validation();catalog=provenance();blind=geometry();bound()
    # Use complete sets of all four fits and evidence paths. Partial runs
    # have no bearing on the nominal comparisons.
    fits=stack('extended/results/fit_*.csv')
    paths=stack('extended/results/bridge_*.csv')
    assert len({(z['case'],z['j'],z['rep']) for z in fits})==len(fits)
    assert len(set(q['seed'] for q in fits))==len(fits)
    for r in fits:
        assert r['case'].split('-')[0] in {t['key'] for t in T}
    passed={c for (c,),g in group(paths,'case').items() if len(g)>=8 and len(g)%4==0}
    assert {nominal(x['key']) for x in T}<=passed
    result=paired.analyze([q for q in paths if q['case'] in passed],fits,'extended')
    cases=unique(result,'case')
    params=group(read('results/extended_params.csv'),'case model')
    out=[];summary0=[]
    for d in catalog:
        key=d['key'];which=d['case'];z=cases[which]
        assert (int(z['n_A']),int(z['n_B']))==(d['A_standard'],d['B_standard']) if d['usable'] else True
        t=blind.get(key,{})
        hub=dict(key=key,name=d['name'],case=which,usable=d['usable'],basis=d['mass_basis'],
                 **column(z,'reps n_A n_B images nrv BF_A0 BF_B0 BF_AB_A BF_AB_B BF_mix BF_min BF_max caution_B closure_selected'))
        a,=params[which,'B'];c,=params[which,'AB']
        hub.update(**column(a,'MB05 MB50 MB95 Plo Phi mB50 mB95 mB95_range aB50 aB95 fracB95'),
            joint95=c['mB95'],**column(t,'PB p_normal p_both p_sign p_block3 p_planet above'),**column(d,'B_id B_tmass B_opt B_nir B_teff_espucd'))
        trials=[r for r in result if r['key']==key]
        hub.update(variants=len(trials),mix_low=min(floats(trials,'BF_mix')),mix_high=max(floats(trials,'BF_mix')),
                   variants_flagged=sum(int(q['caution_B']) for q in trials))
        out.append(hub)
        for row in trials:
            summary0.append(dict(key=key,case=row['case'],nominal=which,
               **column(row,'n_A n_B nrv images BF_A0 BF_B0 BF_AB_A BF_mix caution_B closure_selected'),
               dlnB=row['ln_B0']-z['ln_B0'],dlnmix=row['ln_mix']-z['ln_mix']))
    assert len(out)==14 and sum(int(o['usable']) for o in out)==11
    summary('extended_survey',out);summary('extended_changes',summary0)
    for x in out:
        if x['usable']:print(x['key'],x['variants'],*(round(float(x[k]),4) for k in ('BF_mix','mix_low','mix_high','p_normal','mB95')))
if __name__=='__main__':main()
