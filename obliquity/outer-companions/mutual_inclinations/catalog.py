"""A single row per original host, with independent columns for each source."""
from common import *
def catalog():
    master=by(E/'selection.csv')
    stars=by(E/'gaia_hosts.csv')
    incl=by(RAW/'transit.csv','pl_name')
    j=by(R/'joint_pairs.csv')
    a=by(R/'astro_orbits.csv')
    rv=by(R/'archive_check.csv')
    asoi=by(R/'gaia_asoi.csv')
    dai=by(R/'published_plot_check.csv')
    psi=by(R/'true_spin_angles.csv')
    extra={t['host']:t for t in read(R/'astro_psi_sources.csv') if t['selected']=='1'}
    assert len(master)==303 and len(a)==16
    rows=[]
    for h,r in master.items():
        t=stars[h];s=r['source_id'];planet=r['planet']
        assert t['source_id']==s and t['planet']==planet
        for d in (j,a,rv,asoi,psi,extra):
            if h in d:
                assert d[h]['inner']==planet
                if 'source_id'in d[h]:assert d[h]['source_id']==s
        tr=incl.get(planet,{})
        ii=tr.get('pl_orbincl','') if tr.get('pl_orbincllim','') in ['','0'] else ''
        chosen=psi.get(h,extra.get(h,{}))
        row=dict(host=h,gaia_dr4_source_id=s,inner=planet,inner_period_d=t['period_d'],transit_i_deg=ii,
            lambda_deg=r['lambda_deg'],abs_lambda_deg=abs(float(r['lambda_deg'])) if r['lambda_deg'] else '',
            lambda_avg_error_deg=r['err_deg'],lambda_ref=t['angle_ref'] if r['lambda_deg'] else '',
            psi_used_in_checks_deg=chosen.get('psi',''),psi_check_ref=chosen.get('ref',''),
            epoch_quality=r['use'],epoch_exclusion=r['reason'],nonannual_signal=r['outcome'],
            gaia_asoi_id=asoi.get(h,{}).get('id',''),gaia_asoi_type=asoi.get(h,{}).get('solution',''),
            gaia_asoi_outer_i_deg=asoi.get(h,{}).get('out_i',''),
            b2_outer=j.get(h,{}).get('outer',''),b2_outer_mass_Mj=j.get(h,{}).get('outer_mass_mj',''),
            b2_outer_i_deg=j.get(h,{}).get('out_i',''),b2_minimum_median_deg=j.get(h,{}).get('tilt_min',''),
            b2_primary9=int(h in j and int(j[h]['planetary'])),
            epoch_fit16=int(h in a),epoch_median_min_deg=a.get(h,{}).get('tilt50',''),
            epoch_min16_deg=a.get(h,{}).get('tilt16',''),epoch_min84_deg=a.get(h,{}).get('tilt84',''),
            epoch_frac_m_below13=a.get(h,{}).get('frac_mass_below13',''),
            epoch_period_fraction_10pct=a.get(h,{}).get('frac_period_within10',''),
            archive_RV_i_deg=rv.get(h,{}).get('archive_i',''),archive_RV_period_d=rv.get(h,{}).get('archive_period_days',''),
            dai_same_planet_plot_deg=dai.get(h,{}).get('plot_center_deg','') if h!='TOI-1130' else '',
            dai_excluded_inner_mismatch=int(h=='TOI-1130'))
        rows.append(row)
    assert sum(r['b2_primary9'] for r in rows)==9
    assert sum(r['epoch_fit16'] for r in rows)==16
    assert sum(bool(r['dai_same_planet_plot_deg']) for r in rows)==7
    assert sum(bool(r['b2_outer'] or r['dai_same_planet_plot_deg']) for r in rows)==15
    write('host_crossmatch.csv',rows)
    groups=[]
    for big in [True,False]:
        eligible=[t for t in rows if int(t['epoch_quality']) and (float(t['abs_lambda_deg'])>30)==big]
        flags=[t for t in eligible if t['epoch_fit16']]
        assert len(flags)==sum(int(t['nonannual_signal'])for t in eligible)
        z=np.ones(1)
        for t in flags:
            p=float(t['epoch_frac_m_below13'])
            z=np.convolve(z,[1-p,p])
        q025,q50,q975=np.searchsorted(np.cumsum(z),[.025,.5,.975])
        groups.append(dict(abs_lambda='above 30' if big else 'at most 30',total=len(eligible),
            motion=len(flags),selected_b2=sum(t['b2_primary9']for t in eligible),
            b2_and_motion=sum(t['b2_primary9']for t in flags),
            conditional_E_sub13=z@np.arange(len(z)),conditional_N025=q025,conditional_N50=q50,conditional_N975=q975,
            note='Counts conditional on a single dark companion per flag. Incomplete and not corrected for false detections.'))
    write('counts.csv',groups)
    print('Host rows',len(rows),'with any paired tilt column',len(set(j)|set(rv)|set(a)|set(asoi)|(set(dai)-{'TOI-1130'})))
if __name__=='__main__':catalog()
