"""Extend the visibility reader to a pair of simultaneous polarizations.

Keep the first polarization under the usual names for the transfer audit,
and *all* columns of the second with prefix p12_. Neither can be treated as
a new epoch. No phase or wavelength averaging between polarizations.
"""
import numpy as np
from astropy.io import fits
def single(h,k):
    p=h[0].header
    vis=h['OI_VIS',k].data
    fl=h['OI_FLUX',k].data
    wav=h['OI_WAVELENGTH',k].data['EFF_WAVE'].astype(float)
    keys=('VISDATA','VISERR','FLAG','PHASE_REF','PHASE_REF_COEFF','PHASE_MET_TELFC',
          'OPD_DISP','UCOORD','VCOORD','MJD','REJECTION_FLAG','STA_INDEX','VISDATA_FT')
    o={key:np.array(vis[key]) for key in keys}
    o['lambda']=wav
    assert p['ESO INS SOBJ SWAP']=='NO'
    o['location']=np.array([p['ESO INS SOBJ X'],p['ESO INS SOBJ Y']])
    order=vis['STA_INDEX'];tel=fl['STA_INDEX'].reshape(-1,4)
    a=np.array([[4*(j//6)+list(tel[j//6]).index(b) for b in z] for j,z in enumerate(order)])
    assert np.array_equal(a%4,np.tile([[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],(len(tel),1)))
    fc=fl['OPD_MET_TELFC_MCORR']+fl['OPD_MET_FC_CORR']
    o['flux_met']=fc[a[:,0]]-fc[a[:,1]]
    o['vmet']=vis['OPD_MET_TELFC_MCORR']+vis['OPD_MET_FC_CORR']
    o['dit']=np.array(p['ESO DET2 SEQ1 DIT'])
    assert len(tel)==p['ESO DET2 NDIT']
    assert o['VISDATA'].shape==(6*len(tel),len(wav))
    for key in ('PHASE_MET_TELFC','VISERR','FLAG','PHASE_REF','OPD_DISP'):
        assert o[key].shape==o['VISDATA'].shape,(key,o[key].shape)
    assert np.isfinite(o['MJD']).all()
    e=2*np.pi*o['flux_met'][:,None]/wav
    v=2*np.pi*o['vmet'][:,None]/wav
    checks=np.array([np.sqrt(np.mean(abs(a-b)**2)) for a,b in
            [(e,o['PHASE_MET_TELFC']),(v,o['PHASE_MET_TELFC']),(e,v)]])
    print('polarization',k,'metrology comparison',checks,'flagged',o['FLAG'].mean(),flush=True)
    assert checks[2]<1.e-6 and np.isfinite(checks).all()
    o['check_polar']=checks
    return o
def load_pair(path):
    with fits.open(path) as h:
        ids=sorted(v.header.get('EXTVER') for v in h if v.name=='OI_VIS')
        assert ids==[11,12],ids
        p=h[0].header
        o=single(h,11);b=single(h,12)
        for key in ['MJD','STA_INDEX','UCOORD','VCOORD','location','dit']:
            np.testing.assert_allclose(o[key],b[key],rtol=1.e-7,atol=1.e-9,err_msg=key)
        o.update({'p12_'+key:val for key,val in b.items()})
        o['checked_hdus']=np.array(sum('CHECKSUM' in a.header for a in h))
        assert all('CHECKSUM' not in a.header or (a.verify_checksum()==1 and a.verify_datasum()==1) for a in h)
        o['datamd5']=np.array(p.get('DATAMD5',''))
        params={p[k]:p[k[:-4]+'VALUE'] for k in p if k.startswith('ESO PRO REC1 PARAM') and k.endswith(' NAME')}
    return o,params

