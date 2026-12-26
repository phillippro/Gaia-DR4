"""Cross-check raw inputs, counts, affine invariance and tabulated results."""
import hashlib,json
from astropy.io.votable import parse_single_table
from pathlib import Path
from common import *
import photometry,rp

def main():
    expect=[(33,25,7,6),(108,87,14,11)]
    manifest=json.load(open('inputs/sources.json'))
    assert phot.index.is_unique
    for (n,(sid,t0,z,key)),(ng,nrp,nr,nu) in zip(SNe.items(),expect):
        for suffix in ['.xml','_phot.xml']:
            fn=f'{sid}'+suffix
            assert hashlib.sha256(Path('inputs/'+fn).read_bytes()).hexdigest()==manifest['xp/'+fn]['sha256']
        g=parse_single_table(f'inputs/{sid}_phot.xml').to_table()
        assert len(g)==ng==sum(phot.source_id==sid)
        v=phot.loc[g['transit_id'].data]
        assert np.allclose(v.g_mjd,g['g_obs_time']+55197,rtol=0,atol=.00001)
        for col in ['g_flux','g_flux_error']:
            np.testing.assert_allclose(v[col],g[col],rtol=1e-6)
        with np.load(f'inputs/{sid}_response.npz') as x:
            assert str(x['input_hash'])==manifest[f'xp/{sid}.xml']['sha256']
            assert str(x['library_hash'])==manifest['calibrations.h5']['sha256']
            assert str(x['version'])=='3.0.0'
        samples=rp.spectra(n)
        assert len(samples)==nrp
        count=0
        for k,t,M,y,e,index in samples:
            if not any(a<=t<=b for a,b in rp.windows):continue
            # Algebraic test only. Inject a known line plus a continuum in the fitted basis.
            m=rp.bases[f'{z}_4.0_0']*5.0+rp.bases['base640']*.07+rp.bases['base755']*.2
            assert abs(rp.fit((k,t,M,M@m+.003,e,index),z)['line']-5)<1.e-6
            count+=1
        d=pd.read_csv('results/rvs_epochs.csv')
        assert len(d[d.name==n])==nr and d[d.name==n].use.sum()==nu
        p=photometry.visits(n)
        f=np.interp([245,430,610],p.t,p.f)
        a=photometry.ratio(f)
        assert np.isclose(a,photometry.ratio(3.4*f+5300.))
        results=pd.read_csv('results/shape.csv')
        assert np.isclose(a,results[(results.name==n)&(results.band=='G')].ratio.iloc[0])
        print(n,ng,'G transits,',nrp,'RP spectra,',count,'linear recovery checks, D =',a)
    phase_grid=pd.read_csv('results/phases.csv')
    assert len(phase_grid)==1080 and phase_grid.difference.min()>.15
    print('Verification passed.')
if __name__=='__main__': main()
