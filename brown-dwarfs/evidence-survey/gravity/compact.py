"""Retain the individual GRAVITY science integrations and the phase information.
This archive is independent of the public time-averaged OIFITS maps. Keys
refer to the columns in ASTROREDUCED; wavelengths and lengths are in metres.
"""
from verify_raw import *
import warnings
from astropy.utils.exceptions import AstropyUserWarning
SRC47=Path(os.environ.get('BD_OIFITS',D/'archive'));SRC206=Path(os.environ.get('BD_G206',D/'archive206'))
def load_file(path):
    with fits.open(path) as h:
        p=h[0].header
        cats=list(a.header.get('EXTVER') for a in h if a.name=='OI_VIS')
        assert cats==[10],cats
        vis=h['OI_VIS',10].data;fl=h['OI_FLUX',10].data
        wav=h['OI_WAVELENGTH',10].data['EFF_WAVE'].astype(float)
        o={k:np.array(vis[k]) for k in ('VISDATA','VISERR','FLAG','PHASE_REF','PHASE_REF_COEFF','PHASE_MET_TELFC','OPD_DISP','UCOORD','VCOORD','MJD','REJECTION_FLAG','STA_INDEX','VISDATA_FT')}
        o['lambda']=wav
        if p['ESO INS SOBJ SWAP']=='YES' or abs(p['ESO INS SOBJ X'])>1000:
            o['swap']=np.array(p['ESO INS SOBJ SWAP']=='YES')
        o['location']=np.array([p['ESO INS SOBJ X'],p['ESO INS SOBJ Y']])
        order=vis['STA_INDEX'];tel=fl['STA_INDEX'].reshape(-1,4)
        a=np.array([[4*(j//6)+list(tel[j//6]).index(b) for b in z] for j,z in enumerate(order)])
        assert np.array_equal(a%4,np.tile([[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],(len(tel),1)))
        fc=fl['OPD_MET_TELFC_MCORR']+fl['OPD_MET_FC_CORR']
        o['flux_met']=(fc[a[:,0]]-fc[a[:,1]])
        o['vmet']=vis['OPD_MET_TELFC_MCORR']+vis['OPD_MET_FC_CORR']
        o['dit']=np.array(p['ESO DET2 SEQ1 DIT'])
        assert len(tel)==p['ESO DET2 NDIT']
        # All data of interest occur in complete HDUs. ESO products with only
        # a pipeline digest may not contain the optional FITS checksum cards.
        cards=sum('CHECKSUM' in a.header for a in h)
        assert all('CHECKSUM' not in a.header or (a.verify_checksum()==1 and a.verify_datasum()==1) for a in h)
        o['checked_hdus']=np.array(cards)
        o['datamd5']=np.array(p.get('DATAMD5',''))
        params={p[k]:p[k[:-4]+'VALUE'] for k in p if k.startswith('ESO PRO REC1 PARAM') and k.endswith(' NAME')}
    return o,params
def compare(dir,q):
    if q['hd']=='gl':
        # Keep the full closure-phase and visibility product. Alternate
        # and repeat reductions can be compared without rerunning EsoRex.
        folder=D.parent/'gl229'/'oifits'
        folder.mkdir(exist_ok=True)
        dest=folder/(q['raw']+'_dualscivis.fits')
        src=dir/q['vis']
        assert fingerprint(src)==q['vis_sha']
        if dest.exists():
            assert fingerprint(dest)==q['vis_sha']
        else:shutil.copyfile(src,dest)
        assert fingerprint(dest)==q['vis_sha']
        with fits.open(dest) as h:
            assert len(h['OI_T3',10].data)==4
            assert all('CHECKSUM' not in a.header or (a.verify_checksum()==1 and a.verify_datasum()==1) for a in h)
        return {}
    if q['hd']=='cd':
        pin=Path(os.environ.get('BD_CD_OIFITS',D/'archive_cd'))/('cd_'+q['reference'].split('_')[-1]+'.fits')
        if q['header_match']!='1':return {}
    else:pin=(SRC206 if q['hd'] in ('206','206c','b206','c206') else SRC47)/(q['reference'].split('_')[-1]+'.fits')
    if not pin.exists() or int(q['n_raw'])>1:return {}
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',AstropyUserWarning)
        with fits.open(dir/q['vis']) as f,fits.open(pin,memmap=False) as g:
            a=f['OI_VIS',10].data;b=g['OI_VIS',10].data
            assert len(a)==len(b)
            l=f['OI_WAVELENGTH',10].data['EFF_WAVE'];k=g['OI_WAVELENGTH',10].data['EFF_WAVE']
            assert np.array_equal(l,k) and np.array_equal(a['STA_INDEX'],b['STA_INDEX'])
            x,y=a['VISDATA'],b['VISDATA']
            good=(~a['FLAG'])&(~b['FLAG'])&np.isfinite(x+y)
            nz=good&(abs(y)>0)
            if not nz.any():return dict(n_archive=0)
            return dict(n_archive=nz.sum(),unlike_flags=np.count_nonzero(a['FLAG']!=b['FLAG']),
                ratio_med=np.median(abs(x[nz]/y[nz])),
                rel_norm=np.linalg.norm(x[nz]-y[nz])/np.linalg.norm(y[nz]),
                phase_rms=np.sqrt(np.mean(np.angle(x[nz]/y[nz])**2)),
                delta_mjd=np.max(abs(a['MJD']-b['MJD'])),delta_u=np.max(abs(a['UCOORD']-b['UCOORD'])),
                delta_v=np.max(abs(a['VCOORD']-b['VCOORD'])))
def compact(tag,ix,alt=False):
    suffix='_sky' if alt else ''
    row=next(a for a in rows(D/('products'+tag+suffix+'.csv')) if int(a['ix'])==ix)
    label='obs'+tag+'_'+str(ix)+suffix
    folder=BASE/'run'/label
    path=folder/row['astro']
    assert fingerprint(path)==row['astro_sha']
    out=D/'integrations';out.mkdir(exist_ok=True)
    a,parameters=load_file(path)
    originally={r['key']:r['value'] for r in rows(recipe(tag,'parameters')) if r['reference']==row['reference']}
    different=[k for k in originally if str(parameters.get(k,'')).lower()!=str(originally[k]).lower()]
    assert different==['astro-file'],different
    # Check two metrology conventions independently. Keep both as alternatives.
    met=2*np.pi*a['flux_met'][:,None]/a['lambda']
    vmet=2*np.pi*a['vmet'][:,None]/a['lambda']
    check=dict(flux_corr_RMS=np.sqrt(np.mean((met-a['PHASE_MET_TELFC'])**2)),
               vis_corr_RMS=np.sqrt(np.mean((vmet-a['PHASE_MET_TELFC'])**2)),
               flux_vis_RMS=np.sqrt(np.mean((met-vmet)**2)))
    dest=out/(label+'.npz')
    np.savez_compressed(dest,**a)
    with np.load(dest,allow_pickle=False) as z:
        for key,x in a.items():np.testing.assert_array_equal(z[key],x)
    summary=dict(hd=tag,night=row['night'],ix=ix,label=label,role=row['role'],raw=row['raw'],
                 ndit=row['ndit'],mjd=a['MJD'].mean(),dit=a['dit'],east=a['location'][0],north=a['location'][1],
                 rejection=','.join(map(str,np.unique(a['REJECTION_FLAG']))),bad=a['FLAG'].mean(),
                 products_sha=row['astro_sha'],integrations_sha=fingerprint(dest),size=dest.stat().st_size,
                 cards=int(a['checked_hdus']),datamd5=str(a['datamd5']),**check,**compare(folder,row))
    log=D/'integration_checks.csv'
    import fcntl
    with (BASE/'run'/'integration.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        old={a['label']:a for a in rows(log)} if log.exists() else {}
        old[label]=summary
        tmp=log.with_suffix('.writing')
        write(tmp,list(old.values()))
        tmp.replace(log)
    print(label,'saved',summary,flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('hd',choices=['206','4747','cd','206c','gl'])
    parser.add_argument('index',nargs='+',type=int)
    parser.add_argument('--sky',action='store_true')
    a=parser.parse_args()
    for i in a.index:compact(a.hd,i,a.sky)

