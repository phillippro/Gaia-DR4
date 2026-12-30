"""Verify and assemble HARPS, NIRPS and ESPRESSO observations, with CCF checks.

No duplicated spectra. The older HARPS velocity catalog is matched exactly
by spectrum ID. Retain alternate reductions of the same ESPRESSO exposure
as labelled sensitivity checks only.
"""
from rvs_eso import *
from astropy.io import fits
from collections import Counter
import tarfile,io,sys,hashlib,numpy as np
def validate(H,legacy=False):
    state=[]
    for h in H:
        if legacy and h.verify_datasum()==0 and h.header.get('DATASUM','').strip()=='0' and 'CHECKSUM' not in h.header:
            state.append('zero-placeholder')
        else:
            assert h.verify_datasum()!=0 and h.verify_checksum()!=0
            state.append('verified' if h.verify_datasum()==1 else 'absent')
    return ' '.join(state)
def asnum(r,k):
    try:return float(r[k])
    except (ValueError,TypeError,KeyError):return np.nan
def summary(r,h):
    dt=abs(float(h['MJD-OBS'])-float(r['t_min']))
    assert dt<.00005,(dt,r['parent'])
    return dict(key=r['key'],src=r['parent'],instr=r['instrument_name'],name=r['target_name'],
                released=r['released'],mjd=h['MJD-OBS'],t_exp=r['t_exptime'],mjd_check=dt,obs=r['obs_id'])
def previous():
    hcat=rd(SRC/'hcatW.csv')
    alt=[x for f in sorted(SRC.glob('hcatWA?.csv'))for x in rd(f)]
    assert sorted(alt,key=lambda x:x['adp_dpid'])==sorted(hcat,key=lambda x:x['adp_dpid'])
    H={r['parent']:r for r in selected()}
    out=[]
    for x in hcat:
        r=H[x['adp_dpid']]
        assert r['target_name']==x['tel_object'] and r['instrument_name']=='HARPS'
        d=summary(r,{'MJD-OBS':x['mjd_obs']})
        g=lambda name:asnum(x,'drs_'+name)
        err=g('ccf_noise')
        assert abs(g('ccf_rvc')-g('ccf_rv')+.001*g('drift_rv_used'))<.0002 or not np.isfinite(g('drift_rv_used'))
        d.update(path='RVCAT',product=x['raw_dpid'],version=x['drs_version_number'],variant='main',use=1,mask=x['drs_mask'],
            bjd=g('bjd'),berv=g('berv'),rv=g('ccf_rvc'),error=err,dvrms=g('dvrms'),drift=g('drift_rv_used'),snr=g('snr'),
            bis=g('bis_span'),fwhm=g('ccf_fwhm'),contrast=g('ccf_contrast'),rvobs=g('ccf_rv'),mode=x['ins_mode'])
        out.append(d)
    return out
def late(r,root,ccfs,resources):
    p=root/'hrlate'/(r['tar'].split('/')[-1]+'.tar')
    assert p.stat().st_size==int(r['tarSize'])
    data={}
    with tarfile.open(p,mode='r')as archive:
        for m in archive.getmembers():
            if not m.isfile()or not m.name.lower().endswith('_a.fits'):continue
            tag='ccf'if '_ccf_'in m.name else 'bis'if '_bis_'in m.name else None
            if tag is None:continue
            assert tag not in data
            raw=archive.extractfile(m).read()
            data[tag]=raw
            resources.append(dict(parent=r['parent'],archive=p.name,url=r['tar'],size=p.stat().st_size,sha=sha(p),
                        member=m.name,n=len(raw),memberSHA=hashlib.sha256(raw).hexdigest()))
    assert len(data)==2,(p,data.keys())
    with fits.open(io.BytesIO(data['ccf']))as H,fits.open(io.BytesIO(data['bis']))as H2:
        for z,b in zip([H,H2],['ccf','bis']):
            info=next(r0 for r0 in resources if r0['parent']==r['parent']and '_'+b+'_'in r0['member'])
            info['datasum']=validate(z,True)
        h=H[0].header;v=H2[0].header
        assert h['ESO DRS BJD']==v['ESO DRS BJD'] and abs(h['ESO DRS CCF RVC']-v['ESO DRS CCF RVC'])<1.e-9
        assert h['OBJECT']==r['target_name']
        d=summary(r,h)
        d.update(path='archive',product=p.name,version=h.get('ESO DRS VERSION NUMBER',h.get('ESO PRO REC1 PIPE ID',h.get('ESO DRS VERSION',''))),
            variant='main',use=1,mask=h['ESO DRS CCF MASK'],bjd=h['ESO DRS BJD'],berv=h['ESO DRS BERV'],
            rv=h['ESO DRS CCF RVC'],error=h['ESO DRS CCF NOISE'],dvrms=h['ESO DRS DVRMS'],drift=h['ESO DRS DRIFT RV USED'],
            snr=h.get('ESO DRS SPE EXT SN50',''),bis=v['ESO DRS BIS SPAN'],fwhm=h['ESO DRS CCF FWHM'],contrast=h['ESO DRS CCF CONTRAST'],
            rvobs=h['ESO DRS CCF RV'],mode=h['ESO INS MODE'])
        assert abs(d['rv']-d['rvobs']+.001*d['drift'])<.0002
        ccf=H[0].data.astype('f')
        grid=h['CRVAL1']+np.arange(ccf.shape[-1])*h['CDELT1']
        ccfs[d['src']]=ccf;ccfs[d['src']+'_v']=grid
    return d
def other(r,ccfs):
    p=SRC/'ccf'/(r['CCF'].split('/')[-1]+'.fits')
    assert sha(p)==r['rawHash']
    with fits.open(p)as H:
        validate(H);h=H[0].header
        assert h['OBJECT']==r['target_name']and h['ORIGFILE']==r['orig']
        d=summary(r,h)
        use=r['variant']==('plain'if d['instr']=='ESPRESSO'else 'tell')
        d.update(path='ccf',product=p.name,version=h['ESO PRO REC1 PIPE ID'],variant=r['variant'],use=int(use),
            mask=h.get('ESO QC CCF MASK',''),bjd=h['ESO QC BJD'],berv=h['ESO QC BERV'],rv=h['ESO QC CCF RV'],error=h['ESO QC CCF RV ERROR'],
            dvrms='',drift='',snr=h.get('ESO QC ORDER80 SNR',h.get('ESO QC ORDER40 SNR','')),bis=h.get('ESO QC CCF BIS SPAN',''),
            fwhm=h['ESO QC CCF FWHM'],contrast=h['ESO QC CCF CONTRAST'],rvobs='',mode=h.get('ESO INS MODE',''))
        tag=d['src']+'_'+r['variant']
        ccf=H['SCIDATA'].data.astype('f')
        assert ccf.shape==H['ERRDATA'].data.shape
        ccfs[tag]=ccf;ccfs[tag+'_e']=H['ERRDATA'].data.astype('f')
        ccfs[tag+'_v']=h['ESO RV START']+np.arange(ccf.shape[-1])*h['ESO RV STEP']
    return d
def main():
    ccfs={};resources=[];X=previous()
    print('catalog',len(X),flush=True)
    for r in rd(D0/'manifest_late.csv'):X.append(late(r,Path(sys.argv[1]),ccfs,resources))
    print('harps',len(X),flush=True)
    for r in rd(D0/'manifest_ccf.csv'):X.append(other(r,ccfs))
    print('all',Counter((r['instr'],r['variant'],r['version'],r['mask'],r['mode'])for r in X),flush=True)
    for r in X:
        assert abs(float(r['mjd'])+2400000.5+.5*float(r['t_exp'])/86400.-r['bjd'])<.009
        assert np.isfinite(r['rv']+r['error'])and r['error']>0.
        if r['instr']=='HARPS':
            r['label']=('Hpre'if r['bjd']<2457173. else 'Hpost'if r['bjd']<2459700. else 'Hlate')
        else:r['label']='ESP'if r['instr']=='ESPRESSO'else 'NIR'
        r['vm_s']=1000.*r['rv'];r['sm_s']=1000.*r['error']
    main=[r for r in X if r['use']]
    assert len(main)==len({r['src']for r in main})==len({(r['instr'],r['bjd'])for r in main})==len(selected())
    print('unique',len(main),Counter((r['key'],r['label'])for r in main))
    save(D0/'primary.csv',sorted(X,key=lambda r:(r['key'],r['bjd'],r['variant'])))
    save(D0/'harps21.csv',resources)
    np.savez_compressed(D0/'raw_ccf.npz',**ccfs)
    for label in ['Hlate','ESP','NIR']:
        ids={r['src'] for r in X if r['label']==label}
        np.savez_compressed(D0/f'ccf_{label}.npz',**{k:a for k,a in ccfs.items()if k.split('_')[0]in ids and not k.endswith('_e')})
    repeated=D0/'verify_tar.csv'
    if repeated.is_file():
        expected={r['tar']:r['sha256'] for r in rd(repeated)}
        assert len(expected)==21 and all(expected[r['archive']]==r['sha']for r in resources)
if __name__=='__main__':main()
