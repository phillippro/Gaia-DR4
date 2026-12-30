"""Independent brightness series to compare with stellar velocities.
The TIC and the time axes are validated separately from the K2 series.
Use the cutouts to distinguish the two inner sources from wide B.
"""
from tri_space import *
TIC={434307728:'w03',393649309:'w20',289813241:'w27',293376162:'w32'}
def main(root):
    uri=[r['access_url']for r in rd(DATA/'ccfield.csv')if r['access_url'].endswith('_lc.fits')and r['obs_collection']=='TESS']
    assert len(uri)==12
    uri.extend([v.replace('_lc.fits','_tp.fits')for v in uri if '293376162'in v])
    U={u.split('/')[-1]:u for u in uri}
    fields={r['source_id']:r for r in rd(D/'gaia.csv')}
    src={r['key']:fields[r['a_id']]for r in rd(P/'targets.csv')}
    info=[];q=[]
    for f in sorted(U):
        if not f.endswith('_lc.fits'):continue
        p=root/f
        with fits.open(p)as h:
            z=h[0].header;j=z['TICID'];name=TIC[j]
            a=src[name]
            dx=(z['RA_OBJ']-float(a['ra']))*3600*np.cos(np.radians(z['DEC_OBJ']))+float(a['pmra'])*.0175
            dy=(z['DEC_OBJ']-float(a['dec']))*3600+float(a['pmdec'])*.0175
            delta=np.hypot(dx,dy)
            assert delta<.6,(j,delta,dx,dy)
            if name=='w32':r=convert(root,f,info,U,field=name)
            else:
                info.append(digest(p,U[f],verify(p,h)))
                b=h[1].header;d=h[1].data;seg=z['SECTOR']
                assert b['BJDREFI']==2457000 and b['TIMESYS']=='TDB'
                m=(d['QUALITY']==0)&np.isfinite(d['TIME']+d['SAP_FLUX']+d['PDCSAP_FLUX']+d['SAP_FLUX_ERR'])
                obs={k:np.asarray(d[k][m],dtype='f')for k in ['SAP_FLUX','SAP_FLUX_ERR','PDCSAP_FLUX','PDCSAP_FLUX_ERR','SAP_BKG','MOM_CENTR1','MOM_CENTR2']}
                t=d['TIME'][m].astype(float)
                np.savez_compressed(T0/f'phot_{name}_{seg}.npz',t=t,cad=d['CADENCENO'][m],**obs)
                r=dict(key=name,seg=seg,raw=len(d),good=sum(m),t0=t.min()+2457000.,t1=t.max()+2457000.,crowd=b.get('CROWDSAP'),fraction=b.get('FLFRCSAP'))
            r.update(TIC=j,J2000=delta);q.append(r)
    save(T0/'field_files.csv',info)
    save(T0/'field_times.csv',q,list(dict.fromkeys(k for t in q for k in t)))
    print(len(info),len(q),sum(x['good']for x in q))
if __name__=='__main__':main(Path(sys.argv[1])/'fieldT')

