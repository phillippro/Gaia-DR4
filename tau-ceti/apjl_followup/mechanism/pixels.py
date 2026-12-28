"""Measure signed pixel shapes and impose a controlled signal cap on unsaturated windows."""
from scans import *
from windows import sample, digest
import csv, gzip
from collections import Counter
from pathlib import Path

CROOT=TMP/'metrics'
CROOT.mkdir(exist_ok=True,parents=True)
PITCH=18./(2*np.pi)
# A numerical cap, not an IPD mask. Peak values vary with the actual hardware.
CONDITIONS={'25':(2.5,250000,True),'33':(3.3,250000,True),'39':(3.9,250000,True),
            '45':(4.5,250000,True),'55':(5.5,250000,True),'33low':(3.3,220000,True),
            '33high':(3.3,280000,True),'33flat':(3.3,250000,False)}
GATE4_SECONDS=16*.0009828
def bg_charge(rate,af=2):
    # DR4 epoch_image background is e- per pixel per second.
    # Table 1.3 gives 16 active TDI lines for Gate 4. AF1 bins two AC pixels.
    return np.asarray(rate)*GATE4_SECONDS*np.where(np.asarray(af)==1,2.,1.)
def fourier(p):
    # p is (n,18) in increasing readout time. Use the positive exponential.
    z=np.fft.ifft(p,axis=1)
    one,two=z[:,1],z[:,2]
    amp=abs(two)/np.maximum(abs(one),1.e-9)
    shape=PITCH*.5*np.angle(two*np.conj(one)**2)
    x=8.5+PITCH*np.angle(one*np.exp(-1j*8.5/PITCH))
    return x,shape,amp,one,two

def perturb(X,gm,bg,model):
    gref,limit,subtract=CONDITIONS[model]
    fac=10.**(.4*(gm-gref))
    im=(X-bg[:,None,None] if subtract else X)*fac[:,None,None]
    cap=np.minimum(im,limit)
    _,s0,_,f0,_=fourier(im.sum(2))
    _,s,r,f,_=fourier(cap.sum(2))
    sh=PITCH*np.angle(f*f0.conj())
    change=PITCH*.5*np.angle(np.exp(2j*(s-s0)/PITCH))
    count=(im>=limit).sum((1,2))
    return sh,change,s,r,count

def controls():
    # An independent check of the phase convention and invariances.
    rng=np.random.default_rng(2047)
    I=np.arange(18)
    rngdata=np.exp(-((I[None,:,None]-8.5)/2)**2)*rng.uniform(1.e4,2.e5,(20,18,12))
    full=rngdata.sum(axis=2)
    z=fourier(full)
    x,D,ratio=z[:3]
    for k in [1,2]:
        val=(full*np.exp(1j*I*k/PITCH)).mean(1)
        np.testing.assert_allclose(val,z[2+k],atol=1.e-6)
    np.testing.assert_allclose(fourier(np.roll(full,2,axis=1))[0],x+2,atol=1.e-9)
    np.testing.assert_allclose(fourier(np.roll(full,2,axis=1))[1],D,atol=1.e-9)
    np.testing.assert_allclose(fourier(2.*full+5.e5)[1],D,atol=1.e-9)
    np.testing.assert_allclose(fourier(full[:,::-1])[1],-D,atol=1.e-9)
    for model in CONDITIONS:
        b=np.full(len(x),30.)
        gm=np.full(len(x),6.8)
        v=perturb(rngdata,gm,b,model)
        vr=perturb(rngdata[:,::-1],gm,b,model)
        for i in range(5):np.testing.assert_allclose(vr[i],v[i]*(-1 if i<3 else 1),atol=1.e-8)
        symmetric=.5*(rngdata+rngdata[:,::-1])
        np.testing.assert_allclose(perturb(symmetric,gm,b,model)[0],0.,atol=1.e-8)
    np.testing.assert_allclose(bg_charge([1000.,1000.],[1,2]),[31.4496,15.7248],rtol=1.e-10)
    print('Fourier sign, constant background, translation, reflection and symmetry controls passed.')

def vec(r,k):
    return np.fromstring(r[k][1:-1],sep=',')
def files(k,ids):
    if k=='case':
        for sid in ids:
            with open(ROOT/'raw'/('image_'+sid+'.raw'),'rt',newline='') as f:
                yield from csv.DictReader(f)
    else:
        with gzip.open(CACHE/(k+'.csv.gz'),'rt',newline='') as f:
            yield from csv.DictReader(f)

def reduce(k,ids,t,v,d):
    s=t[t.source_id.isin(ids)]
    vv=v[v.sid.isin(s.sid)]
    pos={(t.source_id[sid],tid):idx for idx,sid,tid in zip(vv.index,vv.sid,vv.transit_id)}
    assert len(pos)==len(vv)
    desired=d[(d.idx.isin(vv.index))&(d.gate==4)].copy()
    mapping={(j,int(af)):ix for ix,j,af in zip(desired.index,desired.idx,desired.af)}
    seen=set(); idx=[];grids={6:[],12:[]};meta={6:[],12:[]}; bad=[]
    allrows=Counter()
    for r in files(k,ids):
        key=r['source_id'],r['transit_id'];allrows[key[0]]+=1
        if key not in pos:continue
        i=pos[key]
        assert i not in seen and int(r['ccd_row'])==v.row[i] and int(r['g_class'])<=1
        seen.add(i)
        na,nc=[vec(r,w).astype(int) for w in ('n_samp_al','n_samp_ac')]
        profile=vec(r,'af19_samples')
        lengths=na[1:]*nc[1:];ends=np.r_[0,np.cumsum(lengths)]
        assert len(profile)==ends[-1] and len(lengths)==9
        f=vec(r,'ccd_proc_flags').astype(np.int64)
        assert f.shape==(20,)
        flag1,flag2=f[:10],f[10:]
        gate=vec(r,'gates')
        values=np.column_stack([vec(r,name) for name in ['background','background_err','sample_pos_al','sample_pos_ac',
                                'sample_size_al','sample_size_ac','shear_term_al','shear_term_ac']])
        for a in range(1,10):
            n=mapping.get((i,a))
            if n is None:continue
            assert (int(gate[a])&15)==4  # high nibble carries extra epoch-image flags
            p=profile[ends[a-1]:ends[a]]
            if na[a]!=18 or nc[a]!=(6 if a==1 else 12) or not np.isfinite(p).all() or p.max()<=0:
                bad.append(n);continue
            grids[nc[a]].append(p.reshape(18,nc[a]))
            meta[nc[a]].append((n,int(flag1[a]),int(flag2[a]),int(gate[a])&240,*values[a]))
    assert set(allrows)==set(ids) and len(seen)==len(pos) and sum(map(len,grids.values()))+len(bad)==len(desired)
    out=[]
    for nc in [6,12]:
        if not grids[nc]:continue
        a=pd.DataFrame(meta[nc],columns=['n','f1','f2','gateflags','bg','bgerr','wal','zac','dal','dac','sw','sz'])
        X=np.asarray(grids[nc])
        n=a.n.values
        dd=d.loc[n];ii=dd.idx.values
        sid=v.sid.values[ii]
        sat=dd.sat.values
        gm=v.g_ipd.values[ii]
        bg=a.bg.values
        assert np.isfinite(gm).all()
        Y=X.sum(2)
        center,D,amp,u1,u2=fourier(Y)
        mx=X.max(axis=(1,2))
        flags1=a.f1.values;flags2=a.f2.values
        code=(flags2>>3)&7
        res=pd.DataFrame(dict(ccd_index=n,idx=ii,sid=sid,af=dd.af.values,peak_e=mx,
              area98=(X>=.98*mx[:,None,None]).sum(axis=(1,2)),
              flux=X.sum((1,2)),edge=(Y[:,0]+Y[:,-1])/Y.sum(axis=1),
              bg=bg,bgerr=a.bgerr.values,flags1=flags1,flags2=flags2,clip=code,gateflags=a.gateflags.values,
              disagree=(code>0)!=sat,x=center,D=D,amp=amp,amp1=18*abs(u1)/Y.sum(axis=1),
              size_al=a.dal.values))
        # These auxiliary differences use Gaia geometry. D above is pixel-only.
        # DR4 images and epoch astrometry have different calibration content.
        # This conversion must not be interpreted as a raw Gaia image fit.
        den=a.dal*a.dac-a.sw*a.sz
        with np.errstate(invalid='ignore',divide='ignore'):
            det_x=((dd.centroid.values-a.wal)*a.dac-(dd.ac.values-a.zac)*a.sw)/den
            det_z=((dd.ac.values-a.zac)*a.dal-(dd.centroid.values-a.wal)*a.sz)/den
        geom=(a.dal.between(58.7,59.2)&det_x.between(-.5,17.5)&det_z.between(-.5,nc-.5))
        res['xLPC']=det_x.where(geom)
        res['zLPC']=det_z.where(geom)
        res['d_phase']=(res.xLPC-dd.phase.values)%1.
        mask=(~sat)&(code==0)&(t.role.values[sid]=='control')&np.isfinite(bg)
        for label in CONDITIONS:
            results=perturb(X[mask],gm[mask],bg_charge(bg[mask],dd.af.values[mask]),label) if mask.any() else [np.array([])]*5
            for name,outcome in zip(('shift','change','shape','amp','capped'),results):
                res.loc[mask,name+label]=outcome
        out.append(res)
    z=pd.concat(out,ignore_index=True).sort_values('ccd_index').reset_index(drop=True)
    assert z.ccd_index.is_unique and z.idx.nunique()<=len(vv)
    audit=dict(batch=k,matched=len(seen),all_images=sum(allrows.values()),all_accepted=int(d.idx.isin(vv.index).sum()),
                gate4=len(mapping),usable=len(z),drop=len(bad),bad_lpc=z.xLPC.isna().sum(),
                special_gate=(z.gateflags>0).sum(),disagreement=z.disagree.sum(),flag0=(z['clip']==0).sum(),code7=(z['clip']==7).sum())
    return audit,z

def packages():
    return dict(case=tab(ROOT/'out/orbits.tsv').source_id.iloc[:8].tolist(),**sample())

def work(partial=False,update=False):
    assert digest((M/'Profiles.md').read_bytes())==(M/'Profiles.sha256').read_text().split()[0]
    controls()
    t,v,d=read()
    reports=[];results=[]
    for k,ids in packages().items():
        if partial and k!='case' and not (CACHE/(k+'.csv.gz')).is_file():continue
        path=CROOT/(k+'.npz')
        audit=CROOT/(k+'.json')
        if update or (k.startswith('dim') and '--refresh-controls' in sys.argv) or not (path.exists() and audit.exists()):
            stat,data=reduce(k,ids,t,v,d)
            pack('metrics/'+k,data)
            audit.write_text(json.dumps(stat,default=int)+'\n')
        else:
            stat=json.loads(audit.read_text())
            data=unpack('metrics/'+k)
        print(k,'gate',stat['gate4'],'kept',stat['usable'],'LPC missing',stat['bad_lpc'],'flags differ',stat['disagreement'],flush=True)
        reports.append(stat)
        results.append(data)
    a=pd.concat(results,ignore_index=True)
    assert a.ccd_index.is_unique
    print(a.groupby(t.role.values[a.sid]).agg(n=('idx','size'),star=('sid','nunique'),shape=('D','median'),
              center=('x','median'),amplitude=('amp','median'),dp=('d_phase','median'),sensitivity=('shift33','median')))
    if not partial:
        assert len(reports)==37 and a.sid.nunique()==216
        save('image_audit',reports)
        save('images_per_star',a.groupby('sid').agg(n=('idx','size'),visits=('idx','nunique'),D=('D','median'),
            center=('x','median'),plateau=('area98','median'),amp=('amp','median'),amp1=('amp1','median'),peak=('peak_e','median'),
            flag_mismatch=('disagree','sum'),lpc=('xLPC','count'),n_sim=('shift33','count'),shift=('shift33','median'),
            response=('change33','median')).reset_index().join(t[['source_id','G','g_model','role','band']],on='sid'))
    return a
def loadpix(partial=False):
    f=[unpack('metrics/'+k) for k in packages() if not partial or (CROOT/(k+'.npz')).exists()]
    return pd.concat(f,ignore_index=True)
if __name__=='__main__':
    work('--partial' in sys.argv,'--build' in sys.argv)
