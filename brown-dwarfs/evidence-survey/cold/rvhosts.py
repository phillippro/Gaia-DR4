"""Primary velocities for other resolved wide pairs.

NSS numbers only initialize a conditional orbital integral. The catalogue
solution is not an independent data term. Time coordinates are BJD TDB.
"""
from rvfield import *
EPOCH=2455197.5+7.5*Y
def load_nss(k,alternate=False):
    src=next(r['a_id']for r in rd(P/'targets.csv')if r['key']==k)
    d=[r for r in rd(P/'data/nss_two_body_orbit.csv')if r['source_id']==src and (r['solution_type']=='OrbitalAlternative')==alternate]
    assert len(d)==1
    return d[0]
def assemble(key,tags):
    if key=='w16':tags.add('faint')
    acc,gaia=veldata(key,'2' if key=='w16' else '1')
    if 'noGaia'in tags:gaia=[]
    if 'onlyGaia'in tags:return acc,gaia
    others=[]
    if key in ('w07','w25','w32'):
        alt={r['src']:r for r in rd(F/'alt.csv')if r['key']==key}
        lamps={r['src']:r for r in rd(P/'spectra14/lamps.csv')if r['key']==key}
        extras={}
        if key in ('w25','w32')and tags.intersection({'audit','serlines','valid','slowrot','deep','tightwidth','hk','cores','additional','hkvalid','colour','linevel','jitter7','modelccf','noisy','central'}):
            extras={r['src']:r for r in rd(P/'spectra25/indices.csv')if r['key']==key}
        templates={}
        if tags.intersection({'linevel','modelccf'}):
            name='iod25' if 'linevel'in tags else 'ccf32'
            templates={q['src']:q for q in rd(P/'spectra25'/(name+'.csv'))if q['key']==key}
        for x in rd(F/'velocities.csv'):
            if x['key']!=key:continue
            t=float(x['bjd']);y=float(x['rv']);sig=float(x['err'])
            site=x['cfg'];sid=x['src']
            if extras:
                tr=extras[sid]
                if 'audit'in tags and(tr['qc']=='FAILED'or float(tr['age'])>3.):continue
                if 'deep'in tags and float(x['snr'])<12.:continue
                if 'tightwidth'in tags and float(x['fwhm'])>7.50:continue
                if 'noisy'in tags and float(x['snr'])<16.:continue
                x.update({k:tr[k]for k in ('hk','ha','hb','na','hac','ehk','blue')})
                x['good_core']=float(tr['ehk'])<.06 and float(tr['blue'])>0.
                if sid in alt:
                    x.update({k:alt[sid][k]for k in ('na','act','crx')})
                if templates:
                    line=templates[sid]
                    y=float(line['rv']);sig=float(line['sigma'])
            if key=='w07':
                stale=lamps[sid]['qc']=='FAILED'or float(lamps[sid]['wave_days'])>3.
                if stale and 'nocut'not in tags and 'calgroup'not in tags:continue
                if stale and 'calgroup'in tags:site='Hold'
            if 'noH'in tags:continue
            if 'ser'in tags:
                ref=alt[sid];y=float(ref['ser']);sig=float(ref['ser_err']);site='S'+site
            if key=='w25' and (not tags.intersection({'ser','linevel'}) or 'mask'in tags):site+='_'+x['mask']
            if key=='w32':
                # Flag broadened CCFs by width alone. Five nights in a
                # row are affected. Compare retained and excluded scans.
                broad=float(x['fwhm'])>7.7
                if 'widthgroup'in tags and broad:site+='a'
                if 'narrow'in tags and broad:continue
            others.append(dict(x,bjd=t,rv=y,err=sig,site=site,exposure=float(x['exposure'])))
    for x in rd(F/'survey.csv'):
        if x['key']!=key:continue
        site=x['site'];t=float(x['bjd'])
        y=float(x['rv']);sig=float(x['err'])
        if 'no'+site in tags:continue
        if site.startswith('S'):
            if 'noS'in tags:continue
            if key!='w07' and 'derived'in tags:y=float(x['differential']);sig=float(x['differr'])
            if key!='w07' and 'jdplus'in tags:t+=.5
            if key!='w07' and 'jdminus'in tags:t-=.5
        if site.startswith('K'):
            if 'noK'in tags:continue
            if 'unc'in tags:y=float(x['unc']);sig=float(x['unc_err'])
        others.append(dict(x,bjd=t,site=site,rv=y,err=sig,exposure=float(x['exposure'])))
    if 'noacc'in tags:acc=0.
    if 'unlinked'in tags:
        assert key=='w03' and len(gaia)==15
        for r in gaia:r.update(err=r['err']*1.e7)
    return acc,others+gaia
def limits(g):
    k=g.key;tags=g.d.tags
    g.epoch=tdb(EPOCH)
    g.sig=.39;g.cap=.95
    if k=='w03':
        # Center the phase interval halfway between the astrometrically
        # ambiguous nodes. Use the official value only to start a proposal.
        a=load_nss(k)
        p=float(a['period'])*(1.-LB);e=float(a['eccentricity'])
        x=tdb(EPOCH+float(a['t_periastron']))
        arg=np.radians(float(a['arg_periastron']))
        g.seed=np.array([p,e,x,arg+.5*np.pi,143.])
        g.plim=(300.,6000.);g.klim=(3.,2000.)
        g.sig=.30;g.cap=.90
        g.step=np.array([.060,.35,.14,.14,.30])
        return
    if k=='w07':
        # Published stellar reflex clock used for starting values only.
        g.seed=np.array([1852.3,.682,2455076.7,np.radians(-57.1),3070.])
        g.step=np.array([.001,.01,.008,.008,.012])
        g.plim=(1350.,2350.);g.klim=(400.,15000.)
        if 'dalal'in tags:g.seed=np.array([1862.529,.632,2456932.45,np.radians(-62.51),2211.55])
        return
    a=load_nss(k,'double'in tags)
    k0=float(a['semi_amplitude_primary']or 10.)*1000.
    g.seed=np.array([float(a['period'])*(1.-LB),float(a['eccentricity']),tdb(EPOCH+float(a['t_periastron'])),np.radians(float(a['arg_periastron'])),k0])
    g.klim=(500.,65000.)
    if k=='w02':
        g.plim=(2.649,2.671);g.step=np.array([.0001,.065,.07,.07,.08])
    if k=='w16':
        g.plim=(14.91,15.19);g.step=np.array([.00055,.11,.11,.11,.15])
    if k=='w05':
        g.plim=(880.,1850.);g.step=np.array([.04,.09,.08,.08,.10]);g.klim=(250.,10000.)
    if k=='w13':
        g.plim=(43.8,44.7);g.step=np.array([.00018,.016,.012,.012,.014])
    if 'half'in tags:g.seed[0]*=.5
    if 'flip'in tags:g.seed[3]+=np.pi
    if 'narrow'in tags:g.sig=.24
    if 'vel'in tags:g.klim=(5.,100000.)
def starmass(k,u):
    if k=='w07':m,s=.937,.066
    else:
        m=float(next(r['fiducial_A_solar']for r in rd(P/'targets.csv')if r['key']==k))
        s=.09*m
    return m+s*ndtri(u)
def probe(k,case):
    from rvlong import Orb
    d=dataset(k,case);g=Orb(d);print(k,case,d.n,' '.join(str(a.n)+a.name for a in d.groups),flush=True)
    x=g.seed
    mat=np.stack([x,x+[0.,0.,0.,np.pi,0.]])
    mu=rv(d.t,mat);res=d.v-mu
    print('init',x,'LL',d.loglike(res),'RMS',np.round([np.std(res[:,b.sl],axis=1)for b in d.groups],2),flush=True)
    z,L=g.mode();a=g.decode(z[None,:])
    print('MLE',a.ravel(),'LL',d.loglike(d.v-rv(d.t,a)),'norm',np.linalg.norm(L,axis=1),flush=True)
if __name__=='__main__':
    for q in sys.argv[1].split(','):probe(*q.split('/'))

