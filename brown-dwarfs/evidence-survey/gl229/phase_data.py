"""Extract measured closure phases from Xuan et al., Zenodo 13851639.
The zip and each member are read as data only. No embedded code is run.
"""
import numpy as np,csv,io,sys,zipfile,json,hashlib
from pathlib import Path
from astropy.io import fits
D=Path(__file__).resolve().parent
URL='https://zenodo.org/api/records/13851639/files/GL229B-orbit-model-octofitter.zip/content'
def write(name,x):
    with open(D/(name+'.csv'),'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for a in x for k in a)));w.writeheader();w.writerows(x)
def decode(payload,file,out,logs,allow_partial=False):
    with fits.open(io.BytesIO(payload),memmap=False) as h:
        p=h[0].header;s=h['OI_T3',10].data;v=h['OI_VIS',10].data
        w=h['OI_WAVELENGTH',10].data
        assert len(s)==4 and len(v)==6 and len(w)==233
        m=np.array(s['MJD'])
        compatible=np.ptp(m)<1.e-6 and np.allclose(v['MJD'],m[0],rtol=0,atol=1.e-6)
        assert compatible or allow_partial
        # A pipeline-rejected detector frame can make the effective epochs
        # of OI_VIS and OI_T3 different. Use OI_T3 geometry and its clock.
        same=(abs(m[:,None]-m[None,:])<1.e-6)&(s['NVALID'][:,None]==s['NVALID'][None,:])
        take=same[np.argmax(same.sum(axis=1))]
        assert sum(take)>=3 and np.ptp(m[take])<1.e-6 and np.ptp(s['INT_TIME'][take])<1.e-6
        if compatible:assert take.all()
        mt=m[take].mean()
        integration=s['INT_TIME'][take].mean()
        assert abs(m[0]-p['MJD-OBS'])<.01
        assert (np.diff(w['EFF_WAVE'])>0.).all()
        b=v['STA_INDEX'];sta=s['STA_INDEX']
        base=np.column_stack([v['UCOORD'],v['VCOORD']])
        transform=np.zeros((4,6))
        error=[];tri_uv=[[] for _ in range(6)]
        for j,(a,c,d) in enumerate(sta):
            for x,y,sign in ((a,c,1),(c,d,1),(a,d,-1)):
                idx=np.flatnonzero((b[:,0]==x)&(b[:,1]==y)).item();transform[j,idx]=sign
            if take[j]:
                x1=np.array([s['U1COORD'][j],s['V1COORD'][j]])
                x2=np.array([s['U2COORD'][j],s['V2COORD'][j]])
                for l,r,vec in ((a,c,x1),(c,d,x2),(a,d,x1+x2)):
                    tri_uv[np.flatnonzero((b[:,0]==l)&(b[:,1]==r)).item()].append(vec)
            error.append(np.max(abs(base[np.where((b==[a,c]).all(1))[0][0]]-[s['U1COORD'][j],s['V1COORD'][j]])))
            error.append(np.max(abs(base[np.where((b==[c,d]).all(1))[0][0]]-[s['U2COORD'][j],s['V2COORD'][j]])))
        assert np.linalg.matrix_rank(transform[take])==3 and all(tri_uv)
        recomputed=np.stack([np.mean(vec,axis=0) for vec in tri_uv])
        uverr=max(np.max(abs(vec-a)) for a,vec in zip(recomputed,tri_uv))
        checked=abs(v['MJD']-mt)<1.e-6
        assert checked.any() and uverr<.001
        assert np.max(abs(base[checked]-recomputed[checked]))<.001
        if compatible:assert max(error)<.001
        else:
            assert np.max(abs(base-recomputed))<.3
            base=recomputed
        wl=w['EFF_WAVE'].astype(float)
        band=(wl>2.025e-6)&(wl<2.15e-6)
        q=np.array(s['T3PHI'],float);err=np.array(s['T3PHIERR'],float)
        good=take[:,None]&(~s['FLAG'])&np.isfinite(q+err)&(err>0.)&(err<180.)
        n=good[:,band].sum(0)
        checksum=sum('CHECKSUM' in t.header for t in h)
        assert all('CHECKSUM' not in t.header or t.verify_checksum()==1 for t in h)
        assert all('DATASUM' not in t.header or t.verify_datasum()==1 for t in h)
        out.append(dict(phi=q,err=err,good=good,band=band,uv=base,T=transform,wave=wl,
                 tm=mt,t0=float(p['MJD-OBS']),duration=integration,flag=s['FLAG'],
                 bandpass=w['EFF_BAND'],stations=sta,nt=s['NVALID']))
        logs.append(dict(id=len(out)-1,path=file,sha256=hashlib.sha256(payload).hexdigest(),bytes=len(payload),
                       checksums=checksum,begin=p['MJD-OBS'],mjd=mt,dur=integration,
                       offset_s=(mt-p['MJD-OBS'])*86400.,sobj=p['ESO INS SOBJ NAME'],
                       n_band=int(sum(band)),valid=int(sum(n)),n3=sum(n>=3),n4=sum(n==4),
                       err50=np.nanmedian(np.where(good[:,band],err[:,band],np.nan)),baseline_max=max(np.linalg.norm(base,axis=1)),
                       uv_error=max(error),uv_reconstructed=int(not compatible),uv_closure=uverr,
                       usable_triangles=sum(take),rejected_t3=' '.join(map(str,np.flatnonzero(~take))),clock_spread_s=np.ptp(m)*86400.))
        print(len(out)-1,round(m[0],5),sum(n>=3),sum(n==4),round(logs[-1]['err50'],2),flush=True)
def main(path):
    data=Path(path).read_bytes()
    assert hashlib.md5(data).hexdigest()=='6c418f7ae8e85e5f3f66ebe73b7b22f5' and len(data)==5038724
    z=zipfile.ZipFile(io.BytesIO(data))
    assert z.testzip() is None
    meta=[dict(file='GL229B-orbit-model-octofitter.zip',url=URL,size=len(data),
        md5=hashlib.md5(data).hexdigest(),sha256=hashlib.sha256(data).hexdigest())]
    info=next(k for k in z.namelist() if k.endswith('.ipynb') and not k.startswith('__'))
    input_cells='\n'.join(''.join(c['source']) for c in json.loads(z.read(info))['cells'] if c['cell_type']=='code')
    obs=[k for k in z.namelist() if k.endswith('.fits') and not k.startswith('__')]
    assert all(Path(k).name in input_cells for k in obs)
    assert len(obs)==24
    out=[];logs=[]
    for file in sorted(obs):
        payload=z.read(file)
        decode(payload,file,out,logs)
    # The April files also occur byte-for-byte in the March directory.
    # Use the entries explicitly referenced by the authors' notebook.
    keep=[]
    for i,r in enumerate(logs):
        sub=r['path'].split('/',1)[1]
        r['used']=int(sub in input_cells)
        if r['used']:
            r['observation']=len(keep);keep.append(i)
        else:r['observation']=''
    assert len(keep)==22 and len(set(r['sha256'] for r in logs))==22
    assert {logs[i]['sha256'] for i in keep}=={r['sha256'] for r in logs}
    out=[out[i] for i in keep]
    d={k:np.stack([r[k] for r in out]) for k in out[0]}
    d['epoch']=np.unique(np.floor(d['tm']-.5),return_inverse=True)[1].ravel()
    assert np.array_equal(np.bincount(d['epoch']),[12,4,3,1,2]) and np.all(np.diff(d['tm'])>0)
    np.savez_compressed(D/'closures.npz',**d)
    write('phase_archive',meta)
    write('phase_log',logs)
if __name__=='__main__':main(sys.argv[1])
