"""Use the GaiaXPy simulator to project H-alpha and test the single-line extraction."""
from measure import *
import yaml

@lru_cache(None)
def operator():
    with np.load(IN/'xp_operator.npz') as s:
        # The original 1 nm grid is stored per 1e-19 W/m2/nm, scale to 1e-17.
        wave=s['wave'];A=np.column_stack((s['bp'],s['rp']))*100
    assert np.all(np.diff(wave)==1)
    cfg=yaml.safe_load((IN/'GaiaGaia.gaiaxpy_dr4.yaml').read_text())['config']
    j=cfg['bands']['values'].index('G')
    proj=[]
    assert cfg['fluxBias'][j]==0
    for arm in ('bp','rp'):
        d=cfg['XpSampling'][arm+'SampledBases']
        assert cfg['XpMerge'][arm+'Weights'][j]==1.
        proj.extend(np.array(d['values']).reshape(-1,d['dimension'])[j])
    return wave,A[:,51:],A@proj

def main():
    lines=[];checks=[]
    with np.load(IN/'bases.npz') as s:bases=dict(s)
    wave,rp,gop=operator()
    for name,(_,z,D,ebv,sid) in SN.items():
        line=bases[f'{z}_4.0_0']
        col=[bases['base'+str(k)] for k in (640,700,755,820,880,960,1040)]+[line]
        with np.load(IN/f'{sid}_response.npz') as r:
            arr=[r['rp_'+i] for i in ('tid','matrix','mask','error')]
        center=656.46*(1+z)
        x=(wave-center)*299792.458/center
        prof=[];labels=[]
        for shape in ['Gaussian','Lorentzian']:
            for width in (2000.,3000.,4500.):
                for offset in (0.,-500.):
                    v=(x-offset)/width
                    p=np.exp(-4*np.log(2)*v**2) if shape=='Gaussian' else 1/(1+4*v*v)
                    p[abs(x)>15000]=0.
                    prof.append(p/p.sum());labels.append((shape,width,offset))
        temp=np.exp(-.5*((wave-center)/4.)**2);temp/=temp.sum()
        np.testing.assert_allclose(temp@rp,line,atol=2.e-12)
        coeff=np.array(prof)@rp
        print(name,'G count per unit line from response and filter',temp@gop,flux_per_line(name,'G')/rate_to_mJy())
        lookup=result('rp_absolute').set_index('tid')
        for tid,M,b,e in zip(*arr):
            t=lookup.loc[tid,'t']
            if not any(a<=t<=b1 for a,b1 in WINDOWS):continue
            X=M[b]@np.array(col).T
            A=np.column_stack([X[:,:-1],np.ones(len(X)),X[:,-1]])/e[b,None]
            response=(np.linalg.pinv(A)[-1]/e[b])@M[b]
            np.testing.assert_allclose(response@line,1.,atol=1.e-7)
            for i,(shape,width,offset) in enumerate(labels):
                lines.append(dict(name=name,tid=tid,t=t,shape=shape,FWHM=width,shift=offset,
                      fraction=coeff[i]@response,G_rate=prof[i]@gop))
        for w in result('window_fluxes').query('name==@name').itertuples():
            checks.append(dict(name=name,start=w.start,G_rate=temp@gop,filter_rate=flux_per_line(name,'G')/rate_to_mJy(),
                               share=w.Q*(temp@gop)/1000,share_filter=w.line_G_share))
    d=save(lines,'line_recovery');save(checks,'G_share')
    print(d.groupby(['name','shape']).fraction.agg(['min','median','max']))
if __name__=='__main__':main()
