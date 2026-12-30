"""Empirical DIT-parity and phase stability diagnostics for GRAVITY.
The main fits use the actual timestamps. Here an alternating readout is
a diagnostic, never a separately observed sky orbit. No hypothesis about
the cause of a parity effect is assumed.
"""
from astrometric import *
from scipy.special import comb
from scipy.optimize import least_squares
from itertools import product
def source(hd,night):
    return associations(hd,night)
def loc(hd,night):
    a=read(OUT/('solutions_%s_standard.csv'%night))
    return location(a[0]).astype(float)
def grouped(d,k):
    a=d[k].reshape(-1,6,len(d['w']));valid=d['valid'].reshape(a.shape)
    return a,valid
def averages(d):
    z,v=grouped(d,'z');m=z.shape[0]
    ans=[]
    for i in (0,1):
        u=v[i::2];n=u.sum(0)
        ans.append(np.where(n>0,np.sum(np.where(u,z[i::2],0.),axis=0)/np.maximum(n,1),np.nan+1j*np.nan))
    return np.array(ans)
def meanphase(y,w):
    use=np.isfinite(y)&(abs(y)>0.)&(w>0.)
    if not use.any():return np.nan,np.nan
    a=y[use]/abs(y[use]);b=w[use];b/=b.sum();x=b@a
    return np.angle(x),abs(x)
def star_parity(hd,night,i):
    if compressed_stars(hd,night):
        with np.load(ref_file(hd,night),allow_pickle=False) as f:
            return f['parity'][list(f['stars']).index(i)]
    return averages(getdata(hd,i))
def channels(hd,night,roles=None,write=True):
    rows=[]
    for r in source(hd,night):
        if roles is not None and r['role'] not in roles:continue
        if r['role']=='on_axis' and compressed_stars(hd,night):
            if not rows or not any(t['role']=='on_axis' for t in rows):
                rows.extend(read(ref_file(hd,night).with_suffix('.csv')))
            continue
        i=int(r['ix']);q=archive(hd,i)
        a=getdata(hd,i)
        n=len(a['mjd'])//6
        # Pair ratios of standard frames are centred at the reference.
        # On science pointings stellar leakage is present, so only report
        # measured quantities and instrument terms here.
        w=q['lambda'];band=(w>2.04e-6)&(w<2.40e-6)
        z=averages(a)
        for b in range(6):
            v=z[0,b]*z[1,b].conj()
            ph,co=meanphase(v[band],np.sqrt(abs(v[band])))
            mjd=a['mjd'][b::6]
            ws=np.c_[a['u'][b::6],a['v'][b::6]]*TAU*MAS
            qz=a['z'][b::6]
            ratio=qz*z[1,b].conj()
            valid=a['valid'][b::6]
            for j in range(n):
                k=6*j+b
                sel=valid[j]&band
                angle,strength=meanphase(ratio[j,sel],np.sqrt(abs(ratio[j,sel])))
                data=dict(hd=hd,night=night,i=i,role=r['role'],b=b,j=j,pair=j//2,even=int(j%2==0),mjd=mjd[j],
                  separation=norm(a['pos']),u=a['u'][k],v=a['v'][k],kept=sel.sum(),
                  parity_rad=ph,parity_coherence=co,theta=angle,coherence=strength,ft=a['ft'][k],sci=np.median(abs(qz[j,band])),
                  noise=np.median(abs(a['error'][k,band])),arc=a['arclength'][k],rejected=q['REJECTION_FLAG'].reshape(-1)[k])
                for name in ['flux_met','vmet','PHASE_MET_TELFC','PHASE_REF','OPD_DISP']:
                    u=q[name][k]
                    data[name]=float(u) if np.ndim(u)==0 else float(np.median(u))
                rows.append(data)
    if write:save('dit_%s'%night,rows)
    return rows
def surface(data,center):
    return Surface(rows(data),center,4.,.22,mode='file')
def controls(hd,night):
    center=loc(hd,night);q=setup(hd,night);r=surface(q,center)
    records=[];scans=[]
    def pair(result,model,which,fp='all',ds=None,margin=1.6):
        w=np.ones(len(result.r)) if ds is None else ds
        a=result.local(center,w,margin)
        if not w.any():return None
        records.append(dict(hd=hd,night=night,model=model,filter=which,file=fp,kept=w.sum(),**a))
        return location(a)
    for label in ['paired','same','cross','odd_ref','even_ref','uniform_dit','cap','flux_balance']:
        s=q
        if label in ['same','cross','odd_ref','even_ref']:
            s=[]
            for t in q:
                refs=np.array([star_parity(hd,night,i) for i in t['refs']])
                z=np.mean(refs,axis=0)
                for parity in [0,1]:
                    ix={'same':parity,'cross':1-parity,'odd_ref':1,'even_ref':0}[label]
                    valid=t['valid'].copy();valid[(np.arange(len(valid))//6)%2!=parity]=False
                    # Change reference phase while leaving the leakage subspace
                    # and amplitude template fixed apart from the phase rotation.
                    s.append(dict(t,valid=valid,refarg=np.angle(z[ix])))
        if label=='uniform_dit':
            z=Surface(rows(s),center,4.,.25,mode='dit')
        elif label in ['paired','cap','flux_balance']:z=r
        else:z=surface(s,center)
        weight=np.ones(len(z.r))
        if label in ('cap','flux_balance'):
            G=z.terms(center)
            for f in np.unique(z.files):
                I=z.files==f
                if label=='flux_balance':
                    group=[I&(z.dits%2==a) for a in [0,1]]
                    targets=np.array([np.abs(G[g,0].sum()) for g in group])
                    for g,k in zip(group,targets):weight[g]=np.mean(targets)/max(k,.03*np.mean(targets))
                else:
                    cap=np.median(G[I,1])
                    weight[I]=np.minimum(1.,1.25*cap/np.maximum(G[I,1],1.e-20))
        for f in ['all']+list(np.unique(z.files)):
            mask=weight*(np.ones(len(weight),bool) if f=='all' else z.files==f)
            for subset,valid in [('all',mask),('even',mask*(z.dits%2==0)),('odd',mask*(z.dits%2==1))]:
                if valid.sum()<2:continue
                pair(z,label,subset,f,valid)
            if f=='all' or label!='paired':continue
            for j in np.unique(z.dits[mask>0])//2:
                if any(v['file']==f and v['pair']==j for v in scans):continue
                a=[mask*(z.dits==(j*2+i)) for i in range(2)]
                if min([m.sum() for m in a])<3:continue
                ev=z.local(center,a[0]);od=z.local(center,a[1]);both=z.local(center,a[0]+a[1])
                e,o=location(ev),location(od)
                v=(e+o)*.5
                scans.append(dict(hd=hd,night=night,file=f,pair=j,east=v[0],north=v[1],diffE=e[0]-o[0],diffN=e[1]-o[1],
                    dist=norm(e-o),combinedE=both['east'],combinedN=both['north'],edge=max(ev['boundary'],od['boundary']),
                    gainE=ev['gain'],gainO=od['gain']))
    save('parity_%s'%night,records)
    if scans:save('intervals_%s'%night,scans)
    tests=[]
    for mode in ('pairs','files'):
        for interior in [False,True]:
            a=[v for v in scans if not interior or not v['edge']]
            if len(a)<2:continue
            x=np.array([[v['diffE'],v['diffN']] for v in a])
            y=np.array([[v['east'],v['north']] for v in a])
            if mode=='files':
                u=np.array([v['file'] for v in a])
                x,y=[np.array([z[u==f].mean(0) for f in np.unique(u)]) for z in (x,y)]
            n=len(x)
            if n<2:continue
            rng=np.random.default_rng(21922+n)
            if n<=17:S=np.array(list(product([-1.,1.],repeat=n)))
            else:S=rng.choice([-1.,1.],(65536,n))
            S[0]=1.
            observed=norm(x.mean(0))
            val=norm(S@x/n,axis=1)
            tests.append(dict(hd=hd,night=night,unit=mode,interior=int(interior),n=n,reference=observed,ntrial=len(val),
              randomization_p=np.mean(val>=observed-1.e-11),dE=x[:,0].mean(),dN=x[:,1].mean(),meanE=y[:,0].mean(),
              meanN=y[:,1].mean(),sdE=y[:,0].std(ddof=1),sdN=y[:,1].std(ddof=1),rho=np.corrcoef(y.T)[1,0]))
    if tests:save('randomization_%s'%night,tests)
if __name__=='__main__':
    hd,night=sys.argv[1:3]
    channels(hd,night)
    controls(hd,night)

