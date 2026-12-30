"""Independent sanity checks. Keep native identifiers as signed 64-bit integers."""
from astropy.io.votable import parse_single_table
from partition import *
import hashlib,json

def raw_data():
    manifest=json.loads((IN/'gaia_sources.json').read_text())
    spec=read('rp_spectra').set_index(['tid','model'])
    phot=read('phot').set_index('transit_id')
    assert phot.index.is_unique
    with np.load(IN/'bases.npz') as f:bases=dict(f)
    variants={'reference':('base',4.,0),'tight':('tight',4.,0),'wide':('wide',4.,0),
              'narrow':('base',2.,0),'broad':('base',8.,0),'blue':('base',4.,-3),
              'red':('base',4.,3),'zero_offset':('base',4.,0),
              'control_blue':('base',4.,-15),'control_red':('base',4.,15)}
    count=0;points=[]
    for n,(t0,z,D,ebv,sid) in SN.items():
        for suffix in ['.xml','_phot.xml']:
            fn=f'{sid}'+suffix
            assert hashlib.sha256((IN/fn).read_bytes()).hexdigest()==manifest['xp/'+fn]['sha256']
        g=parse_single_table(IN/f'{sid}_phot.xml').to_table()
        assert len(g)==sum(phot.source_id==sid)
        v=phot.loc[g['transit_id'].data]
        assert np.allclose(v.g_mjd,g['g_obs_time']+55197,rtol=0,atol=.00001)
        for col in ['g_flux','g_flux_error']:
            np.testing.assert_allclose(v[col],g[col],rtol=1e-6)
        with np.load(IN/f'{sid}_response.npz') as x:
            assert str(x['input_hash'])==manifest[f'xp/{sid}.xml']['sha256']
            assert str(x['library_hash'])==manifest['calibrations.h5']['sha256']
            assert str(x['version'])=='3.0.0'
            tid,M,y,e,mask=[x['rp_'+nm] for nm in ('tid','matrix','flux','error','mask')]
        assert np.min(mask.sum(1))>=20
        for lab,(kind,width,shift) in variants.items():
            coef=[val for key,val in bases.items() if key.startswith(kind) and 600<=int(key[len(kind):])<1100]
            coef.append(bases[f'{z}_{width}_{shift}'])
            for id,P,data,err,b in zip(tid,M,y,e,mask):
                X=P[b]@np.array(coef).T
                if lab!='zero_offset':
                    X=np.insert(X,X.shape[1]-1,1.,axis=1)
                A=X/err[b,None];rhs=data[b]/err[b]
                B=np.linalg.pinv(A)
                p=B@rhs
                se=np.linalg.norm(B[-1])*np.sqrt(max(1.,np.sum((rhs-A@p)**2)/(len(rhs)-len(p))))
                r=spec.loc[(id,lab)]
                np.testing.assert_allclose([p[-1],se,phot.loc[id,'g_flux']*.001],[r.line,r.el,r.g],rtol=1e-6,atol=3.e-7)
                count+=1
        pair=spec.reset_index().query('name==@n and model=="reference"').sort_values('t')
        if n!=DA:continue
        # The two real RP visits nearest day 245 are on days 216 and 315.
        # Repeat using each as an actual start, avoiding interpolation at both ends.
        for lab in variants:
            if lab.startswith('control'):continue
            q=spec.reset_index().query('model==@lab and name==@n').sort_values('t')
            q=q.groupby((q.t.diff()>1).cumsum()).agg(t=('t','mean'),G=('g','mean'),F=('line','mean'))
            q.G*=1000.
            for ta,tb in [(216,612),(315,612),(315,518),(383,518)]:
                a,b=[q.loc[(q.t-t).abs().idxmin()] for t in (ta,tb)]
                k=g_factor(n,lab)
                points.append(dict(lab=lab,a=a.t,b=b.t,Ga=a.G,Gb=b.G,Ha=a.F,Hb=b.F,drop=(a.F-b.F)*k/(a.G-b.G),
                                   residual=(b.G-k*b.F)/(a.G-k*a.F)))
    assert count==1120
    print('Raw G VOTables, XP hashes and all',count,'archived RP fits agree.')
    z=save(points,'paired_endpoints')
    print(z.query('lab=="reference"').round(4).to_string(index=False))

def check_tables():
    assert len(result('rp_absolute'))==112
    assert len(result('line_recovery'))==39*12
    assert len(result('MUSE_registration'))==6
    assert result('MUSE_alignment').iloc[0].max_loo<.15
    assert result('MUSE_injection').iloc[0].delta_in_RP_errors<1.3
    ps=result('partition').query('interval=="fixed"')
    assert .104<ps.share_drop.min()<.106 and .148<ps.share_drop.max()<.149
    # Cross-check thermal calibration independently against the previous snapshot.
    p=result('radii').query('name==@DA and D==53.2 and extra_W2==0')
    prev=read('distance_limits').query('sample=="published"')
    for r in p.itertuples():
        s=prev.loc[(prev.t-r.t).abs().idxmin()]
        np.testing.assert_allclose([s.Tgrey,s.Rgrey/1e16],[r.T,r.R16],rtol=1e-6)
    c=result('compact_limits').query('v==2300 and Tmax==1800')
    for d in (34.8,53.2):
        k=read('distance').query('sample=="published" and D==@d and 518<t<519').iloc[0]
        r=c[c.D==d].iloc[0]
        np.testing.assert_allclose([k.W2limit,k.W2grey],[r.W2fraction,r.W2grey],rtol=1.e-6)
    for r in result('luminosity_scales').query('source=="aperture" and ebv_gri==0').itertuples():
        assert r.G_bracket_min<=r.G_drop<=r.G_bracket_max
        assert abs(r.window_ratio-r.IR_interval_gain/r.gri_loss)<1.e-7
        assert r.G_wind_deficit<r.G_drop
    p=result('echo_colour').query('D==53.2 and cap==1800 and peak_multiple==1 and d==150 and mat=="grey"').iloc[0]
    assert .395<p.grey_compact_lower<.396 and .534<p.grey_compact_upper<.535
    assert len(result('echo_colour_pairs'))==171+15
    assert result('echo_tests').n.sum()==16400
    print('Passed the independent spectral, optical, thermal and echo cross-checks.')
def main():raw_data();check_tables()
if __name__=='__main__':main()
