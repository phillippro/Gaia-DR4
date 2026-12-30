"""Nod-by-nod CD−35 2722 B check. Never use either beam as the
template or as a zero point of the other. The sky-subtracted images
have complementary positive and negative beams on separate pixels.
They can share biases and are *never multiplied* with any IDP series.
"""
from profile_merge import *
from profile_segments import profile_block
from disjoint import prepare
from nodes_api import O,save,read
from pathlib import Path
def test():
    # Validate the shared solver by rebuilding one original IDP block.
    for h in (2,13):
        g=pixels(h,.90)
        meta,y=solve(g,training='profiles')
        q,r=profile_block(h,g,meta,y)
        d=np.load(H/f'block_{h:02d}.npz')
        for k in q:
            if k=='keys':assert list(d[k])==list(q[k])
            else:np.testing.assert_allclose(d[k],q[k],rtol=1.e-7,atol=1.e-6)
    T,Q,P,b,R=pool()
    d=np.load(H/'fit_d50_s075.npz')
    u=len(Q);i=np.r_[0:u,5*u:7*u]
    np.testing.assert_allclose(b[i],d['b'],rtol=1.e-8,atol=1.e-7)
    np.testing.assert_allclose(P[i],d['real'],rtol=1.e-7,atol=1.e-6)
    np.testing.assert_allclose(R[i],d['mismatch'],rtol=1.e-7,atol=1.e-6)
    print('Prior blocks and common profile normal equations verified',flush=True)
def loadset(h,indices):
    base=[]
    frames=read(O/'frames.csv')
    for k in indices:
        with np.load(O/('pixel_%02d.npz'%k)) as z:
            assert int(z['ix'])==k
            raw=z['data'][:,h].astype(float)
            berv=z['berv'];wm=z['ref'][h]
        q=read(O/('cal_%02d.csv'%k))
        for m in (0,1):
            rec=[r for r in q if int(r['beam'])==m and int(r['h'])==h]
            if not rec or float(rec[0]['se'])>=.7:continue
            x,y,e,good,ts,dv,ap,ae=raw[m]
            data=np.array([wm*np.exp(x/C),y,e,good,ts,dv,ap,ae])
            base.append((k,m,data,berv[m],float(rec[0]['se'])))
    return base
def workset(base,m,cut,aperture):
    use=[];cal=[];storage=[]
    for k,j,d,v,se in base:
        if m!=j:continue
        q=d[:6].copy()
        if aperture:
            q[1:3]=d[6:];q[3]=(d[7]>0.)
        a=prepare(q,v,cut)
        if a is None:continue
        x,f,w=a;r=q[4];s=q[5]
        t=(w>0)&(np.arange(len(w))>=10)&(np.arange(len(w))<len(w)-10)
        if sum(t)<180:continue
        b=2.*(x-np.mean(x))/np.ptp(x)
        storage.append(np.column_stack([np.full(sum(t),len(use)),x[t],f[t],w[t],b[t],1.-r[t],s[t]]))
        use.append(k);cal.append(se)
    if len(use)<8:return
    big=np.vstack(storage);big[:,1]-=big[:,1].min()-15.
    return np.array(use),np.array(cal),big
def tags():
    for j,m in enumerate('AB'):
        for opt,cut,aperture in [('opt',.9,False),('dry',.97,False),('box',.9,True)]:
            yield opt+m,j,cut,aperture
def process(h,tag,indices):
    a=loadset(h,indices);rows=[]
    for name,j,cut,aper in tags():
        z=dict(h=h,run=tag,name=name,beam=j,cut=cut,aperture=aper,ok=False)
        q=workset(a,j,cut,aper)
        r=solve(q,training='profiles') if q is not None else None
        if r is None:
            z['why']='coverage';rows.append(z);continue
        meta,y=r;z.update(meta)
        if not (meta['max_dv']<.01 and meta['max_sd']<2. and meta['min_amp']>.35 and meta['max_amp']<1.8):
            z['why']='quality';rows.append(z);continue
        # Refine the rigid expansion point to guard against the small
        # final gradient masquerading as a line-shape change.
        if meta['max_dv']>.00015:
            z['why']='convergence';rows.append(z);continue
        finer=solve(q,1.45,.013)
        if not finer or finer[0]['max_dv']>.01:
            z['why']='alternate';rows.append(z);continue
        prof,c=profile_block(h,q,meta,y,finer=finer)
        z.update(c);z.update(ok=True,why='ok')
        rows.append(z)
        np.savez_compressed(O/f'proj_{tag}_{name}_{h:02d}.npz',**prof)
    print(tag,h,[(r['name'],r['why']) for r in rows],flush=True)
    save(O/f'tested_{tag}_{h:02d}.csv',rows)
def combine(tag,indices):
    rows=[];series=[]
    qc=[r for f in sorted(O.glob('tested_'+tag+'_??.csv')) for r in read(f)]
    assert len(qc)==126
    info=bg.read(D/'epochs.csv')
    full=np.load(H/'fit_d50_s075.npz')
    ref=(full['v'].reshape(3,-1)@full['Q']).T
    orig=np.load(H/'fit_standard.npz')['vel']
    for name,beam,cut,ap in tags():
        ok=[int(r['h']) for r in qc if r['name']==name and r['ok']=='True']
        if not ok:continue
        data=[]
        for h in ok:
            with np.load(O/f'proj_{tag}_{name}_{h:02d}.npz') as d:data.append((h,dict(d)))
        q=np.concatenate([a['ix'] for _,a in data])
        counts=np.bincount(q,minlength=23)[indices]
        print(tag,name,len(data),min(counts),flush=True)
        if min(counts)<3:
            print('insufficient coverage',name,counts,flush=True);continue
        T,Q,P,b,R=combine_segments(data,expect=len(indices))
        assert np.array_equal(T,indices)
        refi=np.searchsorted(full['T'],T)
        t=np.array([float(info[k]['bjd']) for k in T]);u=len(Q)
        for lab,terms,sd in [('rigid',[],0.),('wide',[5,6],.75),('narrow',[3,4],.75)]:
            i=np.concatenate([np.arange(u*j,(j+1)*u) for j in [0]+terms])
            M=P[np.ix_(i,i)].copy();a=b[i].copy()
            if terms:M[u:,u:]+=np.eye(len(i)-u)/sd**2
            V=inverse(M);v=V@a
            F=(v.reshape(-1,u)@Q).T
            cov=Q.T@V[:u,:u]@Q
            shift=Q.T@(V[:u]@R[i,:u])@Q
            assert np.max(abs((V[:u]@P[i,:u])-np.eye(u)))<1.e-7
            z=.5*(a@v-np.linalg.slogdet(M)[1])
            if terms:z-=2.*u*np.log(sd)
            else:
                baseline=z;v0=F[:,0]
            y=dict(run=tag,beam=beam,extraction=name,case=lab,sd=sd,n=len(T),segments=len(ok),min_count=min(counts),
                   nshift=len(q),ln_shape=z-baseline,transfer=np.trace(shift)/u,
                   rms_gain=np.linalg.norm(shift)/np.sqrt(u),r_idp_rigid=np.corrcoef(orig[refi],v0)[0,1],
                   rms_versus_idp=np.std(1000.*v0-orig[refi]),rms=1000.*np.std(F[:,0]),
                   sd_vel=1000.*np.median(np.sqrt(np.diag(cov))))
            if terms:
                y.update(r_odd=np.corrcoef(ref[refi,2],F[:,2])[0,1],r_even=np.corrcoef(ref[refi,1],F[:,1])[0,1],
                     r_idp_velocity=np.corrcoef(orig[refi],F[:,2])[0,1],r_self=np.corrcoef(v0,F[:,2])[0,1],
                     sd_odd=np.std(F[:,2]),sd_even=np.std(F[:,1]),shift_rms=1000.*np.std(F[:,0]-v0))
                for j,k in enumerate(T):
                    series.append(dict(run=tag,ix=k,beam=beam,extraction=name,case=lab,date=info[k]['date'],
                          rigid=v0[j],vel=F[j,0],even=F[j,1],odd=F[j,2],sd_vel=np.sqrt(cov[j,j]),
                          sd_odd=np.sqrt(Q[:,j]@V[2*u:,2*u:]@Q[:,j])))
            rows.append(y)
            if tag=='full':
                np.savez_compressed(H/f'fit_{name}_{lab}.npz',T=T,vel=F[:,0]*1000.,cov=(cov+np.mean(np.diag(V[:u,:u]))/len(T))*1.e6,
                                  C=V,v=v,cols=terms,Q=Q,sd=sd,time=t,M=M,b=a,real=P[i,:],mismatch=R[i,:])
    assert rows
    save(O/f'results_{tag}.csv',rows);save(O/f'night_{tag}.csv',series)
if __name__=='__main__':
    if sys.argv[1]=='check':test()
    else:
        tag=sys.argv[2]
        ix=np.array(sorted(map(int,sys.argv[3].split(','))))
        assert len(ix)==len(np.unique(ix))
        if tag=='full':assert list(ix)==[i for i in range(23) if i!=12]
        if sys.argv[1]=='combine':combine(tag,ix)
        else:process(int(sys.argv[1]),tag,ix)
