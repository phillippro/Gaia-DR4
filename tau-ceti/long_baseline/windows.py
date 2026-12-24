"""Mission-window diagnostics for Tau Ceti. Do not add these to catalogue likelihoods."""
import argparse
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from catalog import ROOT,OUT,WORK,read,sources,save
from motion import RV, AU, RAD, compare, residual, stats

sys.path.insert(0,str(ROOT.parent/'validation'))
from data import Epochs, array, solve
from fetch import digest
from recovery import reduce_many

VAL=ROOT.parent/'validation'
N_NULL=10000


def star(vel=RV):
    path=VAL/'work/astro.csv'
    import json
    from fetch import verify
    verify(path.read_bytes(),json.loads((VAL/'inputs.json').read_text())['files']['astro.csv'])
    g=sources()[1]['DR4']
    s=Epochs(path,plx=g.v[2],rv=vel)
    if not (np.allclose(s.d.ra0,g.v[0],atol=1.e-10,rtol=0.) and
            np.allclose(s.d.dec0,g.v[1],atol=1.e-10,rtol=0.)):
        raise ValueError('Gaia tangent point differs from the catalogue position')
    return s


def hip_design(tab):
    return np.array([tab['CPSI'],tab['SPSI'],tab['PARF'],
                     tab['EPOCH']*tab['CPSI'],tab['EPOCH']*tab['SPSI']]).T


def hip(path):
    a=np.genfromtxt(path,names=True)
    if a.dtype.names!=('BJD','IORB','EPOCH','PARF','CPSI','SPSI','RES','SRES'):
        raise ValueError('Check input columns')
    if np.max(abs(a['CPSI']**2+a['SPSI']**2-1))>.0002: raise ValueError('Invalid scan vectors')
    if (a['SRES']<=0).any(): raise ValueError('Inspect rejection flags')
    return a

def hip_check(a,out):
    x=hip_design(a)
    y=a['RES']/a['SRES']
    A=x/a['SRES'][:,None]
    rows=[]
    for j in range(-1,len(a)):
        keep=np.arange(len(a))!=j
        b=solve(A[keep],y[keep])
        rows.append(dict(omit_row=j+1,orbit=int(a['IORB'][j]) if j!=-1 else 0,
                         scaled_residual=y[j] if j!=-1 else np.nan,
                         chi2=y[keep]@y[keep],max_param=max(abs(b)),
                         **dict(zip(['east','north','plx','pmra','pmdec'],b))))
    save(out,'hip_deletion',rows)
    winner=np.argmin([row['max_param'] for row in rows])
    # Require a unique match to the published normal equations, with one rejection allowed.
    matches=[row for row in rows if row['max_param']<.005]
    if len(matches)!=1 or not winner or int(read('hip2_esa.csv')['f1'])!=1:
        raise ValueError('Ambiguous Hipparcos reconstruction')
    return np.delete(a,winner-1),winner


def gaia_source(g,b):
    # Design order east, north, mu_e, mu_n, parallax.
    return g.shift(np.r_[b[:2],b[4]-g.v[2],b[2:4]-g.v[3:]])


def gaia_offsets():
    d=pd.read_csv(VAL/'results/bright/target.tsv',sep='\t')
    return {row.method:row.offset/1000 for row in d[d.period_d==0].itertuples()}


def exposure(s,hh,gg,out):
    g=gg['DR4']
    h=hh['Hip2']
    dt=g.epoch-h.epoch
    offs=gaia_offsets()
    rows=[]
    for method in ('median','weighted'):
        for correction,off in [('none',0.),('external',offs[method])]:
            def fit(train):
                b,_,_,ys=s.reduce(train)
                return b+solve(s.h[train],ys[method][train]-off)
            b=fit(np.ones(len(s.ids),bool))
            def predict(b):
                return residual(h.v,gaia_source(g,b).v,dt,RV)[2:4]
            point=predict(b)
            jack=np.stack([predict(fit(s.groups!=j)) for j in np.unique(s.groups)])
            u=jack-jack.mean(axis=0)
            cov=u.T@u*(len(u)-1)/len(u)
            rows.append(dict(method=method,offset=correction,position_e=b[0],position_n=b[1],
                             pmra=b[2],pmdec=b[3],plx=b[4],east=point[0],north=point[1],
                             norm=np.linalg.norm(point),jk_e=np.sqrt(cov[0,0]),
                             jk_n=np.sqrt(cov[1,1]),jk_en=cov[0,1],
                             min_e=jack[:,0].min(),max_e=jack[:,0].max(),
                             min_n=jack[:,1].min(),max_n=jack[:,1].max()))
    save(out,'epoch_estimates',rows)
    return pd.DataFrame(rows)


def perspective(s,tab,hh,gg,out):
    # Compare identical synthetic positions, changing only the assumed radial velocity.
    g,h=gg['DR4'],hh['Hip2']
    assumed=float(read('all_source_astrometry.csv')['rv_used_in_astrometry'])
    assumed_star=star(assumed)
    x0,x1=assumed_star.x[s.mask],s.x[s.mask]
    b=np.r_[0.,0.,g.v[3:],g.v[2]]
    delta=(x1-x0)@b
    colour=array(s.d.colour_factor_al)[s.mask]
    hx=hip_design(tab)
    hb=np.r_[0.,0.,h.v[2:]]
    hd=(hx@hb)*(1/(1+tab['EPOCH']*h.v[2]/RAD*RV/AU)-1)
    hbias=solve(hx/tab['SRES'][:,None],hd/tab['SRES'])
    rows=[]
    for name,w in [('ccd',np.ones(len(x0))), ('formal',1./s.err[s.mask]),
                   ('visit',np.repeat(1./np.sqrt(s.mask.sum(1)),s.mask.sum(1)))]:
        for use_colour in [False,True]:
            x=np.column_stack([x0,colour]) if use_colour else x0
            z=solve(x*w[:,None],delta*w)[:5]
            gc=gaia_source(g,b-z)
            for k,hc in [('as_published',h),('assume_zero_rv',h.shift(-hbias))]:
                r,c=compare(hc,gc)
                rows.append(dict(weights=name,colour=use_colour,hip=k,
                                 gaia_e_bias=z[0],gaia_n_bias=z[1],gaia_pmra_bias=z[2],
                                 gaia_pmdec_bias=z[3],gaia_plx_bias=z[4],
                                 hip_pmra_bias=hbias[3] if k!='as_published' else 0.,
                                 hip_pmdec_bias=hbias[4] if k!='as_published' else 0.,
                                 **stats(r[2:4],c[2:4,2:4])))
    save(out,'mission_perspective',rows)
    return pd.DataFrame(rows)


def curvature(s,out):
    # Fixed two-component acceleration test. Times are barycentric years.
    raw=s.y[s.mask]
    x=s.x[s.mask]
    group=np.repeat(s.groups-1,s.mask.sum(1))
    offsets=gaia_offsets()
    result=[]
    for method in ['median','weighted']:
        yy=reduce_many(s,raw[None],method)[0]
        for correct,off in [('none',0.),('external',offsets[method])]:
            h=s.h
            hx=np.c_[h,.5*s.time[:,None]**2*h[:,:2]]
            z=yy-off
            b0=solve(h,z)
            b1=solve(hx,z)
            y0=x@(s.reduce()[0]+b0)+off
            q0=np.linalg.qr(h)[0]
            q1=np.linalg.qr(hx)[0]
            def power(y):
                def rss(q):
                    return np.square(y-y@q@q.T).sum(1)
                return 1-rss(q1)/rss(q0)
            obs=power(z[None])[0]
            rng=np.random.default_rng(810226)
            signs=rng.choice([-1.,1.],size=(N_NULL,group.max()+1))
            null=[]
            for draws in np.array_split(signs,40):
                simulated=y0+(raw-y0)*draws[:,group]
                null.extend(power(reduce_many(s,simulated,method)-off))
            g=np.array(null)
            result.append(dict(method=method,offset=correct,acc_e=b1[-2],acc_n=b1[-1],
                               power=obs,exceed=int(sum(g>=obs)),trials=len(g),
                               p=(sum(g>=obs)+1)/(len(g)+1)))
    save(out,'gaia_curvature',result)
    return pd.DataFrame(result)


def run(hip_file,out=OUT):
    tab=hip(hip_file)
    good,j=hip_check(tab,out)
    hh,gg=sources()
    s=star()
    info=dict(digest_hip=digest(hip_file.read_bytes()),hip_rows=len(tab),hip_groups=len(np.unique(tab['IORB'])),
              inferred_rejection=j,gaia_visits=len(s.ids),gaia_groups=s.groups.max(),gaia_ccd=s.mask.sum(),
              rv_DR4=float(read('all_source_astrometry.csv')['rv_used_in_astrometry']))
    save(out,'scans',[info])
    print(info,flush=True)
    print(perspective(s,good,hh,gg,out).query("hip=='as_published'")[['weights','colour','gaia_pmra_bias','gaia_pmdec_bias','east','north','p']])
    print(exposure(s,hh,gg,out)[['method','offset','east','north','jk_e','jk_n']])
    print(curvature(s,out))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('hip_file',type=Path)
    p.add_argument('--out',type=Path,default=OUT)
    arg=p.parse_args()
    run(arg.hip_file,arg.out)
