"""Test source confusion on the sight line to J0147+3453."""
from field import *
from oldfield import prepare,times,motion
from plates import properties,noise,solve,points
from astropy.io.votable import parse
from epochs import sha
FIELD='318121218229077632'
def sky(k):
    s,A,B,g,ga=prepare(k)
    # The observed coordinates of the field star and the target set the
    # identity gate and relative orientations, never a fit to their motions.
    c,=[r for r in g if r['source_id']==FIELD]
    b=ga[s['b_id']]
    q=[b,c]
    off=project(A,np.array([float(r['ra'])for r in q]),np.array([float(r['dec'])for r in q]))
    pm=np.array([[float(r[k])for k in ('pmra','pmdec')]for r in q])
    plx=np.array([float(r['parallax'])for r in q])
    return q,off,pm,plx
def ps1(k):
    q,off,pm,plx=sky(k);a=prepare(k)[1]
    det={r['detectID']:r for r in rd(F/(k+'_obj.csv'))}
    ref=defaultdict(list)
    for r in rd(OUT/'references.csv'):
        if r['key']==k and r['id']!=FIELD and np.hypot(float(r['east']),float(r['north']))>1.e4:ref[r['im']].append(r)
    fresh=[];ps=[]
    for r in rd(OUT/'corrected.csv'):
        if r['key']!=k:continue
        p=det[r['det']]
        fp=np.array([float(r['pfE']),float(r['pfN'])])
        pred=off+float(r['t'])/365.25*pm+plx[:,None]*fp
        match=[v for v in det.values() if v['imageID']==p['imageID'] and v['detectID']!=p['detectID']]
        match=[v for v in match if np.linalg.norm(project(a,float(v['ra']),float(v['dec']))-pred[1])<400.]
        assert len(match)<=1
        fwhm=float(p['psfMajorFWHM']);dxy=pred[1]-pred[0];sep=np.linalg.norm(dxy)
        z=dict(r);z.update(fwhm=fwhm,sep=sep,comp='',
            paired=int(len(match)>0),ratio='',snr_c='',e_c='',n_c='',sig_c='',dx_meas='',dy_meas='',res=0)
        if match:
            v=match[0];xc=project(a,float(v['ra']),float(v['dec']))
            z.update(comp=v['detectID'],ratio=float(v['psfFlux'])/float(p['psfFlux']),snr_c=float(v['psfFlux'])/float(v['psfFluxErr']),
                e_c=xc[0]-pred[1,0],n_c=xc[1]-pred[1,1],sig_c=np.hypot(float(v['raErr']),float(v['decErr']))*1.e3/np.sqrt(2.),
                dx_meas=xc[0]-float(r['east']),dy_meas=xc[1]-float(r['north']))
            z['res']=int(z['snr_c']>=5. and float(v['psfQfPerfect'])>=.90 and float(v['psfMajorFWHM'])<1.6
                         and fwhm<1.45 and sep/fwhm>2300. and float(r['snr'])>=10.)
        g=ref[p['imageID']];assert len(g)>=10
        u,w=solve(np.array([properties(x) for x in g]),np.array([[float(x['dx']),float(x['dy'])]for x in g]),np.array([noise(x)for x in g]))
        d=points(properties(z,False),u,w,np.array([float(z['east']),float(z['north'])]),noise(z,False))
        for v in ('whE','whN','z'):d.pop(v)
        z.update(d);z.update(nref=len(g))
        z['dref']=np.hypot(float(r['east0'])-z['east0'],float(r['north0'])-z['north0'])
        fresh.append(z)
    save(OUT/'clear09.csv',fresh)
    print('PS1',len(fresh),sum(r['paired']for r in fresh),sum(r['res'] for r in fresh),max(r['dref']for r in fresh),flush=True)
def control(k):
    s,A,_,_,_=prepare(k);q,off,pm,pi=sky(k);base=BASE/(k+'.csv')
    data=[];info=[]
    for tab in ('ASTROMETRY','PHOTOMETRY'):
        p=F/('near09_'+tab+'.votable')
        tree=parse(str(p));d=tree.get_first_table()
        assert dict((p.name,str(p.value))for p in d.params)['release']=='Gaia DR4'
        table=d.to_table(use_names_over_ids=True)
        assert set(map(str,table['source_id']))=={FIELD}
        url='https://gea.esac.esa.int/data-server/data?ID='+FIELD+'&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_'+tab+'&FORMAT=votable&DATA_STRUCTURE=DATAMODEL_GAIA'
        info.append(dict(file=p.name,url=url,n=len(table),sha=sha(p)))
        if tab=='PHOTOMETRY':
            flux=[]
            for r in table:
                x=dict(key='c09',body='B',source_id=FIELD,transit_id=r['transit_id'])
                for col in ('g_mag','g_flux','g_flux_error','rp_flux','rp_flux_error','bp_flux','bp_flux_error'):
                    x[col]=r[col]if not np.ma.is_masked(r[col])else ''
                flux.append(x)
            save(OUT/'flux09.csv',flux)
            continue
        for r in table:
            if r['blended'] or r['multipeak']:continue
            t,y,e,v,h,used=[np.ma.asarray(r[f],dtype=float).filled(np.nan)for f in ('obs_time_tcb','centroid_pos_al','centroid_pos_error_al','scan_pos_angle','colour_factor_al','used_by_agis_al')]
            ok=(used==1)&(t>0)&(e>0)&np.isfinite(t+y+e+v+h)
            if ok.sum()<4:continue
            w=e[ok]**-2
            mean=lambda x:np.average(x[ok],weights=w)
            rot=frame(float(r['ra0']),float(r['dec0']))[:2]@A.T
            u,n,p=np.array([mean(np.sin(np.deg2rad(v))),mean(np.cos(np.deg2rad(v)))])@rot
            day=(mean(t)+float(r['obs_time_bary_corr']))/8.64e13
            chi=w@((y[ok]-mean(y))**2)/(ok.sum()-1)
            data.append(dict(key='c09',body='B',source_id=FIELD,transit_id=r['transit_id'],mode='standard',day=day,t=day-7.5*365.25,
               y=mean(y)-MAS*p,u=u,v=n,colour=mean(h),pf=r['parallax_factor_al'],n=int(ok.sum()),formal=w.sum()**-.5,chi=chi,
               scaled=np.sqrt(max(chi,1.)/w.sum()),sigma=np.hypot(w.sum()**-.5,.20),blended=0,multi=0,raw=mean(y),shift=-p*MAS))
    old=[v for v in rd(base) if v['mode']=='standard']
    a=[dict(v,key='c09')for v in old if v['body']=='A']
    save(BASE/'c09.csv',sorted(a+data,key=lambda r:float(r['t'])))
    save(OUT/'field09.csv',info)
    m=[]
    for v in rd(base):
        if v['body']=='A':continue
        d=off[1]-off[0]+float(v['t'])/365.25*(pm[1]-pm[0])
        u,n=float(v['u']),float(v['v'])
        al=u*d[0]+n*d[1]+float(v['pf'])*(pi[1]-pi[0])
        ac=n*d[0]-u*d[1]
        m.append(dict(mode=v['mode'],transit=v['transit_id'],t=v['t'],al=al,ac=ac,sep=np.hypot(al,ac),
                      ctime=min(abs(float(v['t'])-r['t']) for r in data)*86400.))
    save(OUT/'projections09.csv',m)
    print('Gaia',len(a),len(data),*[sum(z['mode']=='standard' and min(abs(z['al']),abs(z['ac']))>cut for z in m)for cut in [0,500,900,1200]],flush=True)
if __name__=='__main__':
    ps1('w09');control('w09')
