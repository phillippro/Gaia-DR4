"""Supplementary same-release orbits and the historical RV controls."""
from offset_training import *
from companion_checks import raw,sky_coeff,orbit_record
from positive import held

def main():
    lock()
    assert st.digest(eg.R/'DR4_check.md')==(eg.R/'DR4_check.sha256').read_text().split()[0]
    p=st.original()
    refs=st.table('lick',UP/'training/inputs').set_index('hip_id')
    historic=p.s[p.s.hip_id.isin(refs.index)]
    assert len(historic)==11 and historic.rv_control.sum()==8
    supp=raw('nss_two_body_orbit_supp')
    a=supp[supp.source_id.isin(historic.source_id)]
    assert len(a)==a.source_id.nunique()==3 and set(a.solution_type)=={'OrbitalAlternative'}
    out=[]
    for r in a.itertuples():
        j,=np.flatnonzero(p.s.source_id.values==r.source_id)
        s=p.stars[j]
        t=refs.loc[s.hip]
        assert s.hip in [112724,68895,83000]
        A=st.kepler(s.a,r.period,r.eccentricity,st.EPOCH+r.t_periastron)
        coeff=sky_coeff(r)*1.e3*r.semi_major_axis
        v=A@coeff
        # Independent check from tabulated photocentre Thiele--Innes constants.
        T=np.array([r.b_thiele_innes,r.a_thiele_innes,r.g_thiele_innes,r.f_thiele_innes])*1.e3
        check=np.max(abs(A@T-v))
        assert check<.3
        K=2*np.pi*eg.AU/(r.period*86400.)*r.semi_major_axis/r.parallax*np.sin(np.deg2rad(r.inclination))/np.sqrt(1.-r.eccentricity**2)
        for m,key in enumerate(st.METHODS):
            for name in ['raw','visits']:
                idx=p.train[p.train!=j]
                b=st.fit(p,m,name,idx,excluded=[j])
                z=orbit_record(s,key,m,name,s.X,A,v,r.solution_type,r.period,'same_Gaia',coefficients=b)
                y=s.y[:,m]-s.corr(b)
                e=held(s,m,y,s.X)
                L=eg.cross_operator(s.X,s.g)
                eg.check(eg.rms(e-L@v),z['cv_fixed'])
                u=st.residual(s.X,v)
                c=st.residual(s.X,s.corr(b))
                out.append(dict(hip_id=s.hip,source_id=s.sid,method=key,model=name,
                     earlier_tier=s.st.tier,n_cal=len(idx) if name=='visits' else 0,
                     period=r.period,period_se=r.period_error,axis_mas=r.semi_major_axis,axis_se=r.semi_major_axis_error,
                     e=r.eccentricity,inc=r.inclination,plx_mas=r.parallax,rv_used=r.rv_used,
                     K_dark_mps=K,n_rv=t.N_RV,rms_mps=t.rms_mps,span_d=t.span_d,sky_difference_uas=check,
                     no_orbit=z['base'],fixed=z['cv_fixed'],signed=z['cv_shape'],free=z['cv4'],
                     fixed_gain=z['base']-z['cv_fixed'],signed_gain=z['gain_shape'],free_gain=z['gain4'],
                     fixed_residual_rms=z['predicted_rms'],scale=z['scale'],free_axis_uas=z['radius'],
                     component_of_correction=(u@c)/(u@u)))
    x=pd.DataFrame(out)
    eg.save('nss_orbits',x)
    cols=['hip_id','method','model','period','K_dark_mps','rms_mps','fixed_gain','signed_gain','free_gain','scale','component_of_correction']
    print(x[cols].round(4).to_string(index=False))
    for _,a in x.groupby(['hip_id','method']):
        q=a.set_index('model')
        eg.check(q.loc['raw','scale']-q.loc['visits','scale'],q.loc['visits','component_of_correction'])
if __name__=='__main__':main()
