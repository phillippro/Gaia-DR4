"""Calibrate the extra CCD scatter with within-transit contrasts in field stars.
A free along-scan intercept per transit removes the stellar motion common to it.
All provided DR4 errors enter the likelihood. Measurements are not repeated.
"""
import csv, hashlib, json, argparse
from pathlib import Path
import numpy as np
from astropy.table import Table
from scipy.optimize import minimize
from scipy.linalg import helmert
from gate_stars import selection, OUT, WORK, SRC

def extract(rows,meta):
    flags=np.ma.filled(np.ma.vstack(rows['used_by_agis_al']),False).astype(bool)
    assert not flags[:,0].any()
    group,af=np.where(flags)
    def col(k):
        v=np.ma.vstack(rows[k]).astype(float)
        a=np.ma.filled(np.broadcast_to(v,flags.shape,subok=True),np.nan)[flags]
        assert np.isfinite(a).all(),(k,meta['source_id'])
        return a
    t=(col('obs_time_tcb')+col('obs_time_bary_corr'))/(86400e9*365.25)-7.5
    y=col('centroid_pos_al')
    err=col('centroid_pos_error_al')
    g=col('gates').astype(int)
    angle=np.deg2rad(col('scan_pos_angle'))
    s,c=np.sin(angle),np.cos(angle)
    z=col('parallax_factor_al')
    cf=col('colour_factor_al')
    x=np.array([float(meta[k]) for k in ('ra','dec','parallax','pmra','pmdec')])
    x[0]=(x[0]-float(rows['ra0'][0]))*3.6e6*np.cos(np.deg2rad(float(rows['dec0'][0])))
    x[1]=(x[1]-float(rows['dec0'][0]))*3.6e6
    rv=float(meta.get('radial_velocity','') or 0.)
    if not np.isfinite(rv):rv=0.
    f=1/(1+rv*86400*365.25/149597870.7*x[2]/206264806.24709636*t)
    X=np.column_stack([s,c,z*f,s*t*f,c*t*f])
    R=y-X@x
    # Repeat after fitting motion, colour and acceleration. Only the
    # sub-transit change matters. The catalogue projection is the default.
    X2=np.column_stack([X,cf,s*t*t,c*t*t])
    Xprior=np.zeros((1,X2.shape[1]))
    Xprior[0,5]=1/.085e-3
    b=np.linalg.lstsq(np.vstack([X2/err[:,None],Xprior]),np.r_[R/err,0.],rcond=None)[0]
    R2=R-X2@b
    assert len(y)>0 and min(err)>0 and np.isfinite(R2).all()
    # A unit colour coefficient corresponds to the supplied Gaussian prior
    # width in the shared-transit diagnostic. Design columns 7:15 in matrix.
    X2[:,5]*=.085
    return np.column_stack([group,af,g,err*1.e3,R*1.e3,R2*1.e3,X2])


def blocks(file,names,meta):
    path=OUT/file
    code=Path(__file__).read_bytes().split(b'def blocks(')[0]
    key=hashlib.sha256(path.read_bytes()+code+json.dumps([meta[n] for n in names]).encode()).hexdigest()
    target=OUT/(file+'.npz')
    if target.exists():
        with np.load(target) as a:
            if str(a['key'])==key:
                return {n:a[n] for n in names}
    data={}
    t=Table.read(path,format='votable')
    ids=np.asarray(t['source_id'],dtype=np.int64)
    assert set(map(str,ids))==set(names),(file,set(names)-set(map(str,ids)))
    for name in names:
        rows=t[ids==int(name)]
        assert len(set(rows['transit_id']))==len(rows)
        data[name]=extract(rows,meta[name])
    np.savez_compressed(OUT/(file+'.part.npz'),key=key,**data)
    (OUT/(file+'.part.npz')).replace(target)
    print('Processed',file,flush=True)
    return data


def data(probe=False):
    s=selection()
    meta={x['source_id']:x for x in s}
    requests=json.loads((OUT/'requests.json').read_text())
    if probe: requests={'probe.dat':dict(ids=['6542969984934147968','6541884144186572800','4996584567835662848'])}
    inventory=[];allrows=[];n=0;off=0;hashes={};seen=set()
    for file,r in requests.items():
        path=OUT/file
        with path.open('rb') as f:
            f.seek(-55,2)
            assert b'</VOTABLE>' in f.read(),file
        hashes[file]=hashlib.sha256(path.read_bytes()).hexdigest()
        cache=blocks(file,r['ids'],meta)
        for name in r['ids']:
            assert name not in seen
            seen.add(name)
            raw=cache[name]
            g=raw[:,2]
            counts={f'g{k}':int((g==k).sum()) for k in [4,7,8,9]}
            use=np.isin(g,[4,7,8,9])
            j=raw[use].copy()
            _,j[:,0]=np.unique(j[:,0],return_inverse=True)
            inventory.append(dict(source_id=name,mag=meta[name]['mag'],bp_rp=meta[name]['bp_rp'],ruwe=meta[name]['ruwe'],
                        n=len(raw),other=int((~use).sum()),n_transits=len(np.unique(j[:,0])),**counts))
            if len(j):
                j[:,0]+=off
                off=int(j[-1,0])+1
                allrows.append(np.column_stack([np.full(len(j),n),j]))
                n+=1
        print(file,len(inventory),off,flush=True)
    assert SRC not in seen and (probe or len(inventory)==len(meta))
    return np.vstack(allrows),inventory,hashes


def gather(probe=False):
    part='mini' if probe else 'field'
    x,inventory,hashes=data(probe)
    with (OUT/(part+'_stars.csv')).open('w',newline='') as out:
        w=csv.DictWriter(out,list(inventory[0]));w.writeheader();w.writerows(inventory)
    (OUT/(part+'_sha256.json')).write_text(json.dumps(hashes,indent=2)+'\n')
    np.savez_compressed(OUT/(part+'.npz'),matrix=x)
    print('Field sample',len(inventory),'stars',len(x),'CCDs',np.unique(x[:,3],return_counts=True),flush=True)
    return x


class Contrasts:
    def __init__(self,rows,model='pooled',alt=False):
        self.rows=rows
        self.model=model
        self.star,g,af,gate=rows[:,:4].astype(int).T
        self.id=np.unique(g,return_inverse=True)[1]
        self.first=np.r_[0,np.flatnonzero(np.diff(self.id))+1]
        assert np.array_equal(self.id[self.first],np.arange(len(self.first)))
        self.n_star=int(self.star.max())+1
        self.st=self.star[self.first]
        self.err=rows[:,4]/100.
        self.r=rows[:,6 if alt else 5]/100.
        self.cat=np.zeros(len(g),int)
        if model=='pooled':self.cat=(gate!=4).astype(int)
        elif model=='split':self.cat=np.searchsorted([4,7,8,9],gate)
        elif model!='common':raise ValueError(model)
        self.n=max(self.cat)+1
        assert sorted(np.unique(self.cat))==list(range(self.n))
    def calc(self,x,mult=None,per=False):
        n=self.n
        add=lambda a:np.add.reduceat(a,self.first)
        d=self.err**2+x[:n][self.cat]
        w=1/d
        y=self.r-np.r_[0.,x[n:]][self.cat]
        W=add(w)
        e=y-(add(w*y)/W)[self.id]
        ll=.5*(add(np.log(d)+e**2*w)+np.log(W))
        if per:return np.bincount(self.st,weights=ll,minlength=self.n_star)
        grad_v=.5*(w-(1/W)[self.id]*w*w-e**2*w*w)
        grad_b=-e*w
        if mult is not None:
            ll=ll*mult[self.st]
            grad_v*=mult[self.star]
            grad_b*=mult[self.star]
        return ll.sum(),np.r_[np.bincount(self.cat,weights=grad_v),np.bincount(self.cat,weights=grad_b)[1:]]
    def fit(self,mult=None,x0=None):
        if x0 is None:x0=np.r_[np.ones(self.n)*.6,np.zeros(self.n-1)]
        obj=minimize(self.calc,x0,jac=True,args=(mult,),method='L-BFGS-B',
                     bounds=[(0.,None)]*self.n+[(None,None)]*(self.n-1),
                     options=dict(ftol=1.e-13,gtol=1.e-6,maxiter=500))
        if not obj.success and np.linalg.norm(obj.jac)>1.e-3:raise ValueError(obj)
        return obj.x
    def verify(self):
        x=np.linspace(.9,1.4,2*self.n-1)
        dx=np.eye(len(x))*1.e-5
        grad=np.array([self.calc(x+a)[0]-self.calc(x-a)[0] for a in dx])/(2.e-5)
        err=max(abs(grad-self.calc(x)[1]))
        assert err<1.e-4
        # Compare explicit orthonormal contrasts with the integrated likelihood
        # for representative stars. The additive constant is log(n) per transit.
        total=0.
        for j in np.unique(self.id[self.star==0]):
            ok=self.id==j
            d=self.err[ok]**2+x[:self.n][self.cat[ok]]
            y=self.r[ok]-np.r_[0.,x[self.n:]][self.cat[ok]]
            H=helmert(len(d))
            V=(H*d)@H.T
            u=H@y
            total+=.5*(np.log(len(d))+np.linalg.slogdet(V)[1]+u@np.linalg.solve(V,u))
        assert abs(total-self.calc(x,per=True)[0])<1.e-7
        return float(err)
    def physical(self,x):
        return np.r_[np.sqrt(x[:self.n]),x[self.n:]]*100.

def pairs(rows):
    # Robust scale diagnostic from same-gate pair differences, shown separately.
    # These pairs are not independent, and furnish no independent error bar.
    from scipy.optimize import brentq
    from scipy.stats import norm
    output={}
    group,af,gate=rows[:,1:4].astype(int).T
    first=np.r_[0,1+np.flatnonzero(np.diff(group))]
    ii=[];jj=[]
    for k in range(1,9):
        j=np.flatnonzero(group[:-k]==group[k:])
        ii.append(j)
        jj.append(j+k)
    i=np.hstack(ii);j=np.hstack(jj)
    assert len(i)==sum(m*(m-1)//2 for m in np.diff(np.r_[first,len(group)]))
    for r in [4,7,8,9]:
        select=(gate[i]==r)&(gate[j]==r)
        if not np.any(select):continue
        i1=i[select];j1=j[select]
        var=rows[i1,4]**2+rows[j1,4]**2
        diff=np.abs(rows[i1,5]-rows[j1,5])
        def excess(s):return np.median(diff/np.sqrt(var+2*s*s))-norm.ppf(.75)
        scale=0. if excess(0)<=0 else brentq(excess,0.,5000.)
        output[r]=dict(n_pairs=len(var),n_stars=len(set(rows[i1,0])),u=float(scale))
    return output


def summarize(rows,model,nfold=12):
    m=Contrasts(rows,model)
    x=m.fit()
    alt=Contrasts(rows,model,True)
    z=alt.fit(x0=x)
    result=dict(gradient_error=m.verify(),excess_uas=m.physical(x).tolist(),
                with_colour_motion=m.physical(z).tolist(),negative_log_density=m.calc(x)[0])
    ids=np.random.default_rng(41131).permutation(m.n_star)%nfold
    delete=[];loss=[];evals=[]
    for f in range(nfold):
        train=(ids!=f).astype(float)
        y=m.fit(train,x)
        delete.append(m.physical(y))
        loss.append(m.calc(y,1.-train)[0])
        evals.extend(m.calc(y,per=True)[ids==f])
    result.update(delete_group=np.round(delete,5).tolist(),held_out_sum=float(sum(loss)),
                  held_out_by_star=evals,jackknife=(np.std(delete,0)*np.sqrt(nfold-1)).tolist())
    if m.n==2:
        extra=np.sqrt(np.maximum(0.,np.array([v[1]**2-v[0]**2 for v in delete])))
        result.update(pooled_increment=100.*np.sqrt(max(0,x[1]-x[0])),
                      increment_jk=float(np.std(extra)*np.sqrt(nfold-1)))
    return result


def run(refresh=False):
    if refresh or not (OUT/'field.npz').is_file():x=gather()
    else:x=np.load(OUT/'field.npz')['matrix']
    groups,gates=x[:,1].astype(int),x[:,3].astype(int)
    use=np.isin(groups,list(set(groups[gates==4])&set(groups[gates!=4])))
    by_gate={}
    for gate in [4,7,8,9]:
        h=gates==gate
        mixed=np.intersect1d(groups[h],groups[~h])
        by_gate[gate]=dict(stars=len(set(x[h,0])),count=int(h.sum()),transits=len(set(groups[h])),mixed=len(mixed),
                          formal=np.quantile(x[h,4],[.16,.5,.84]).tolist())
    result=dict(by_gate=by_gate,n_star=len(np.unique(x[:,0])),n_obs=len(x),n_transit=len(set(groups)),
            mixed_transits=len(set(groups[use])),mixed_stars=len(set(x[use,0])),pair_check=pairs(x))
    assert result['n_star']==102
    print(result,flush=True)
    for model in ['common','pooled','split']:
        r=summarize(x,model,17)
        print(model,'estimate',np.round(r['excess_uas'],1),'jackknife',np.round(r['jackknife'],1),
              'alternative',np.round(r['with_colour_motion'],1),'heldout',r['held_out_sum'],flush=True)
        if model!='common':
            change=np.subtract(result['common']['held_out_by_star'],r['held_out_by_star'])
            r.update(held_out_improvement=float(change.sum()),stars_improved=int((change>0).sum()),
                     stars_changed=int((abs(change)>1.e-5).sum()))
        result[model]=r
        (OUT/'fit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    # How representative is HD 4113 A of the comparison sample?
    a,=list(csv.DictReader((WORK/'inference'/'all_source_astrometry.csv').open()))
    a['radial_velocity']='5.06'
    obs=Table.read(WORK/'epoch.xml',format='votable')
    f=extract(obs,a)
    assert len(f)==679 and np.sum(f[:,2]==4)==654
    target=np.column_stack([np.zeros(len(f)),f])
    test=Contrasts(target,'pooled')
    result['target_check']=dict(pairs=pairs(target),
                excess_uas=test.physical(test.fit()).tolist(),n_transit=len(test.first))
    print('target',result['target_check'],flush=True)
    (OUT/'fit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--refresh',action='store_true')
    run(**vars(p.parse_args()))
