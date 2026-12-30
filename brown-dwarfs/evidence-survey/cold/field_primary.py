"""Pan-STARRS positions for the light centre of each stellar subsystem.

Apply the same leave-source-out calibration as for B. Store off-diagonal
covariance for measurements sharing one optical plate solution. Only
the search cone uses target catalogue coordinates and motion.
"""
from select_list import P,D,rd,save
from collections import defaultdict,Counter
import os,sys
import numpy as np
from plates import properties,noise,solve,points
F=P/'field'/'clocks'
A=F/'joint'
KEYS=('w23','w30','w33')
def paths(key):
    t='deep'if key!='w30'else ''
    return D/'field'/t,F/t
def read_one(key):
    from field import frame,project
    from astropy.time import Time
    from astropy.coordinates import get_body_barycentric
    from astropy import units as u
    src,old=paths(key)
    item=next(r for r in rd(P/'targets.csv')if r['key']==key)
    ids=[item[c+'_id']for c in 'ab']
    a,b=[next(t for t in rd(F/'centres.csv')if t['id']==i)for i in ids]
    gaia,gaib=[next(v for v in rd(D/'gaia.csv') if v['source_id']==i)for i in ids]
    orig=frame(float(a['ra0']),float(a['dec0']))
    ref=frame(float(gaib['ra']),float(gaib['dec']))
    src0=project(orig,float(gaia['ra']),float(gaia['dec']))
    d=rd(src/(key+'_field.csv'))
    rows=[]
    zz=project(orig,np.array([float(x['ra'])for x in d]),np.array([float(x['dec'])for x in d]))
    ix=np.where(np.linalg.norm(zz,axis=1)<2300.)[0]
    t=Time([float(d[i]['obsTime'])for i in ix],format='mjd',scale='utc')
    tau=t.tcb.jd-(2455197.5+7.5*365.25)
    observer=get_body_barycentric('earth',t,ephemeris='builtin').xyz.to_value(u.au).T
    par=-observer@orig[:2].T
    mu=np.array([float(gaia[k])for k in ('pmra','pmdec')])
    pred=src0+np.outer(tau/365.25,mu)+float(gaia['parallax'])*par
    lat,lon=np.deg2rad([20.707,-156.257])
    ra,dec=float(gaib['ra']),np.deg2rad(float(gaib['dec']))
    H=np.deg2rad(280.46061837+360.98564736629*(t.utc.jd-2451545.)-ra)+lon
    si,co=np.sin(dec),np.cos(dec)
    alt=np.sin(lat)*si+np.cos(lat)*co*np.cos(H)
    zen=np.c_[np.cos(lat)*np.sin(H),np.sin(lat)*co-np.cos(lat)*si*np.cos(H)]/alt[:,None]
    position=project(ref,np.array([float(d[i]['ra'])for i in ix]),np.array([float(d[i]['dec'])for i in ix]))
    rot=orig[:2]@ref[:2].T
    for k,i in enumerate(ix):
        r=d[i]
        get=lambda key:float(r[key])
        y=zz[i]
        sn=get('psfFlux')/max(1.e-18,get('psfFluxErr'))
        es=np.hypot(get('raErr'),get('decErr'))*1.e3/np.sqrt(2.)
        est=get('psfMajorFWHM')*1.e3/max(2.35*sn,.1)
        saturated=int(bool(int(r['infoFlag'])&(128|4096)))
        bad=int(bool(int(r['infoFlag3'])&(8|16|32|256|512|8192)))
        gate=np.linalg.norm(y-pred[k])
        ok=int(get('psfQfPerfect')>=.90 and sn>5. and get('psfFluxErr')>0. and 0.<es<150.
            and .25<get('psfMajorFWHM')<2.5 and not(saturated or bad)and gate<1100.)
        row=dict(key=key,im=r['imageID'],mjd=get('obsTime'),t=tau[k],band='-grizy'[int(r['filterID'])],
                id=ids[0],obj=r['objID'],det=r['detectID'],ra=r['ra'],dec=r['dec'],
                east=position[k,0],north=position[k,1],eastA=y[0],northA=y[1],
                pfE=par[k,0],pfN=par[k,1],air=r['airMass'],ze=zen[k,0],zn=zen[k,1],
                snr=sn,formal=es,psf=est,qf=r['psfQfPerfect'],good=ok,
                color=float(gaia['phot_g_mean_mag'])-float(gaia['phot_rp_mean_mag']),gate=gate,flags=r['infoFlag3'],
                sat=saturated,bad=bad,chi=r['psfChiSq'],ra_cos=rot[0,0],ra_sin=rot[0,1],dn_e=rot[1,0],dn_n=rot[1,1],
                flux=r['psfFlux'],sigma=r['psfFluxErr'])
        rows.append(row)
    return rows
def reduce_one(key):
    src,old=paths(key)
    raw=[r for r in rd(A/'raw.csv') if r['key']==key]
    targets=next(r for r in rd(P/'targets.csv') if r['key']==key)
    exclude={targets[x+'_id']for x in 'ab'}
    behind={r['mjd']:r for r in rd(old/'corrected.csv') if r['key']==key}
    frames=defaultdict(list);flat=defaultdict(list)
    for r in rd(old/'references.csv'):
        if r['key']!=key:continue
        assert r['id']not in exclude
        frames[r['im']].append(r);flat[r['mjd']].append(r)
    def choice(o):
        g=frames[o['im']];h=flat[o['mjd']]
        return h if len(g)<6 and len(h)>len(g)else g
    accepted=[];checks=[];audit=[]
    for r in raw:
        g=choice(r)
        shared=0;fallback=int(g is flat[r['mjd']])
        detail=dict(key=key,im=r['im'],det=r['det'],band=r['band'],good=r['good'],sat=r['sat'],
                  bad=r['bad'],mjd=r['mjd'],nref=len(g),fallback=fallback,used=int(r['good']=='1'and len(g)>=5))
        audit.append(detail)
        if not detail['used']:continue
        assert r['det']not in {q['det']for q in g}
        M=np.array([properties(q) for q in g])
        Y=np.array([[float(q['dx']),float(q['dy'])]for q in g])
        s=np.array([noise(q)for q in g])
        T=properties(r);R0=np.array([float(r[q])for q in ('ra_cos','ra_sin','dn_e','dn_n')]).reshape(2,2)
        U,V=solve(M,Y,s)
        D=R0@T
        op=points(D,U,V,np.array([float(r['eastA']),float(r['northA'])]),noise(r,False))
        c=np.zeros((2,2));partner=''
        if r['mjd']in behind:
            b=behind[r['mjd']];partner=b['im']
            g2=choice(b)
            same={x['det']for x in g}&{x['det']for x in g2}
            if same:
                # Check identity for the full overlapping reference
                # set, never apply a full correction to a partial overlap.
                assert len(same)==len(g)==len(g2),(key,r['im'],len(same),len(g),len(g2))
                T2=properties(b,False)
                diff=T2@U-np.array([float(b['de']),float(b['dn'])])
                assert np.max(abs(diff))<1.e-6
                c=D@V@T2.T;shared=len(same)
        op.update(shared=shared,partner=partner,nref=len(g),fallback=fallback,
             crossEE=c[0,0],crossEN=c[0,1],crossNE=c[1,0],crossNN=c[1,1])
        for name in ('z','whE','whN'):del op[name]
        accepted.append({**r,**op})
        for j,a in enumerate(g):
            m=np.arange(len(g))!=j
            u,v=solve(M[m],Y[m],s[m])
            t=points(M[j],u,v,Y[j],s[j])
            checks.append(dict(key=key,im=r['im'],mjd=r['mjd'],band=r['band'],id=a['id'],G=a['G'],color=a['color'],**t))
    assert len(accepted)==len({r['mjd']for r in accepted})
    print(key,len(raw),len(accepted),Counter(r['band']for r in accepted),sum(bool(r['shared'])for r in accepted),flush=True)
    return accepted,checks,audit
if __name__=='__main__':
    A.mkdir(exist_ok=True)
    if sys.argv[1]=='raw':
        records=[r for k in KEYS for r in read_one(k)]
        save(A/'raw.csv',records)
        print(len(records),sum(x['good']for x in records),sum(x['sat']for x in records))
    else:
        runs=[reduce_one(k)for k in KEYS]
        for name,z in zip(['corrected','residuals','audit'],zip(*runs)):
            save(A/(name+'.csv'),[r for g in z for r in g])
