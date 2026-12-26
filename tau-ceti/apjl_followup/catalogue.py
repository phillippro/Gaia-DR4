"""One row per bright OrbitalAlternative track in the period census.

Do not add further rows for the five nearby-star tracks or the detailed fits.
All derived quantities refer to the specific listed solution.
"""
from paths import *
def dataset():
    key='source_id'
    def indexed(t):
        v=t.set_index(key)
        assert v.index.is_unique
        return v
    z=indexed(out('orientation'))
    x=indexed(out('oa_elements'))
    d=indexed(out('projection_checks').query("sample=='family'"))
    cov=indexed(out('oa_covariance'))
    f=indexed(out('field_predictions').query("method=='median'"))
    for tab in [x,d,cov,f]:assert set(tab.index)==set(z.index)
    r=z[['HIP','HD','run','flags','strict_sample','G','color']].copy()
    for k in ['HIP','HD']:r[k]=r[k].astype('Int64')
    r['P_d']=x.P
    r['sigma_P_d']=x.dP
    r['e']=x.e
    r['alpha_mas']=x.alpha
    r['sigma_alpha_mas']=x.dalpha
    r['incl_deg']=x.inc
    r['node_deg']=x.node
    r['omega_deg']=x.omega
    r['tp_d']=x.t0
    r['parallax_mas']=x.plx
    r['nominal_K_ms']=x.K
    r['central']=z.middle
    r['primary']=(z.run=='supp')&z.middle&(z.G<3.81)
    r['external']=z.external
    r['eligible']=z.eligible
    r['color_inside']=Czone(r.color)
    r['n_visits']=z.n_visit
    r['n_groups']=z.groups
    r['gate4_fraction']=z.f_gate
    r['saturation_fraction']=z.f_sat
    r['C']=d.C
    r['C_field1']=d.fov1
    r['C_field2']=d.fov2
    r['C_omit_min']=d.omit_min
    r['C_omit_max']=d.omit_max
    r['C_cov_usable']=cov.used
    r['C_p05']=cov.cos_q05
    r['C_p50']=cov.cos_q50
    r['C_p95']=cov.cos_q95
    r['orbit_as_offset_uas']=d.equivalent_AL_offset
    r['field_median_uas']=f.predicted
    r['lost_to_parallax']=d.parallax_loss
    r['lost_to_target_offset']=d.C**2
    r['offset_fit_by_circle']=d.circular_offset_power_at_period
    r['offset_fit_at_year']=d.circular_offset_power_at_year
    scores=out('orientation_scores').query("mode=='frozen' and nuisance=='five'")
    for m in ['median','weighted']:
        for model,label in [('raw','raw'),('old','affine'),('visits','visit')]:
            t=indexed(scores[(scores.method==m)&(scores.model==model)])
            assert set(t.index)==set(z.index if model=='raw' else z[z.eligible].index)
            r[m+'_'+label+'_rms_uas']=t.base
            r[m+'_'+label+'_gain_uas']=t.gain_fixed
    v=indexed(out('rvs_fits').query("sample=='family' and selection=='keep' and noise=='profile'"))
    assert set(v.index)<=set(z.index)
    r['rvs_n']=v.n.astype('Int64')
    r['rvs_b_ms']=v.b
    r['rvs_group_error_ms']=v.se_group
    r=r.sort_values(['primary','G'],ascending=[False,True]).reset_index()
    assert len(r)==147 and r.primary.sum()==28
    assert (r[r.primary].C>0).all()
    return r
if __name__=='__main__':
    data=save('annual_orbits',dataset(),16)
    print('Annual orbital inventory',data.shape, 'columns including selection and projection terms.')
    print(data.query("primary and eligible")[['median_raw_gain_uas','median_visit_gain_uas']].describe().round(1))
