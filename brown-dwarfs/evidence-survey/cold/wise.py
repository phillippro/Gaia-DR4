"""External WISE and NEOWISE astrometric checks.

Work at the single-exposure level. Group by observing season, direction
and survey. Use differences of field stars for the reference frame.
Do not treat repeated WISE positions as independent Gaia-quality data.
"""
from oldfield import prepare,times,motion,IRSA
from field import *
def newton(A,delta,var):
    # Isotropic weights deliberately use the trace of the 2D uncertainty
    # ellipse, which bounds the largest eigenvalue even with unknown rho.
    w=1./var
    x=np.median(delta,axis=0)
    for _ in range(6):
        frac=np.linalg.norm(delta-x,axis=1)/np.sqrt(var)
        v=w*np.minimum(1.,2.25/np.maximum(1.e-8,frac))
        x=np.average(delta,axis=0,weights=v)
    rss=(v*np.sum((delta-x)**2,axis=1)).sum()
    factor=max(1.,rss/(2.*max(len(v)-1,1)))
    return x,factor/v.sum(),np.average(A,axis=0,weights=v),rss,factor
def sample(k,tab):
    s,A,B,g,ga=prepare(k);b=ga[s['b_id']]
    observed=rd(F/(k+tab+'.csv'))
    assert len(observed)<100000 and len({r['source_id']for r in observed})==len(observed)
    d=sorted([r for r in observed if int(r['qual_frame'])>=5 and float(r['qi_fact'])>.49 and r['moon_masked'][:2]=='00'
       and r['cc_flags'][:2]=='00' and r['w1snr'] and float(r['w1snr'])>=8.
       and float(r['w1sat'])==0. and int(r['nb'])==1 and r['w1rchi2'] and
       float(r['w1rchi2'])<=3. and 0<float(r['sigra'] or 0)<.5 and 0<float(r['sigdec'] or 0)<.5],
       key=lambda q:float(q['mjd']))
    def col(name):return np.array([float(x[name])for x in d])
    if not len(d):return [],[],[],[]
    mjd=col('mjd')
    season=np.cumsum(np.r_[0,np.diff(mjd)>36.])
    tau,xyz=times(Time(mjd,format='mjd',scale='utc'))
    # Solar elongation has two branches at each sky position. The sign
    # avoids folding asc/desc offsets into the orbital velocity.
    pole=np.array([0.,-np.sin(np.deg2rad(23.439)),np.cos(np.deg2rad(23.439))])
    sense=np.sign(xyz@np.cross(B[2],pole)).astype(int)
    pos=project(A,col('ra'),col('dec'))
    var=(col('sigra')**2+col('sigdec')**2)*1.e6+35.**2
    anchors=np.c_[tau,-xyz@A[0],-xyz@A[1],mjd]
    out=[];ref=[];flags=[];target=[]
    # At sub-arcsec precision, the motion correction within a season can
    # be evaluated directly for the target. References use the central time
    # for the identity gate, followed by their actual exposure times.
    q=g+[b];h=len(g)
    base=project(A,np.array([float(x['ra'])for x in q]),np.array([float(x['dec'])for x in q]))
    ids=np.array([r['source_id']for r in q])
    pm=np.array([[float(x['pmra']),float(x['pmdec'])]for x in q])
    plx=np.array([float(x['parallax'])for x in q])
    for sn,se in sorted(set(zip(season,sense))):
        rows=np.where((season==sn)&(sense==se))[0]
        u=rows[len(rows)//2]
        centre=base+tau[u]/365.25*pm+plx[:,None]*anchors[u,1:3]
        near=cKDTree(centre)
        dist,match=near.query(pos[rows],k=2)
        # This gate is >= 10 times the possible orbit signal. No clipping
        # against Gaia orbital predictions, or a frame derived from B.
        accepted=(dist[:,0]<1600.)&(dist[:,1]>6500.)
        idx=rows[accepted];ix=match[accepted,0]
        blocks=[]
        for j in np.unique(ix):
            ii=idx[ix==j]
            if len(ii)<3:continue
            assert len({d[r]['mjd']for r in ii})==len(ii)
            dt=tau[ii]/365.25
            yy=pos[ii]-np.outer(dt,pm[j])-plx[j]*anchors[ii,1:3]
            z,v,at,chi,mul=newton(anchors[ii],yy,var[ii])
            # Restore the offsets at the effective epoch. The correction
            # is identically zero in the weighted mean at that epoch.
            gpos=z+pm[j]*at[0]/365.25+plx[j]*at[1:3]
            if j==h:
                for l in ii:
                    target.append(dict(key=k,tab=tab,sn=sn,sense=se,id=d[l]['source_id'],mjd=mjd[l],east=pos[l,0],north=pos[l,1],
                              snr=d[l]['w1snr'],mag=d[l]['w1mpro'],chi=d[l]['w1rchi2'],sigma=np.sqrt(var[l])))
            blocks.append((j,z-base[j],v,at,gpos,len(ii),mul,np.median([float(d[l]['w1mpro'])for l in ii])))
        t=[a for a in blocks if a[0]==h]
        stars=[a for a in blocks if a[0]!=h and 9.5<=a[7]<15.0]
        flags.append(dict(key=k,tab=tab,sn=sn,sense=se,mjd=mjd[u],n=len(rows),n_target=t[0][5] if t else 0,n_stars=len(stars),
                          nkept=int(bool(t)) * int(len(stars)>=4),raw=len(observed)))
        if not t or len(stars)<4:continue
        p,=t
        dx=np.array([a[1]for a in stars]);vv=np.array([a[2]for a in stars])+40.**2
        at=np.array([a[3]for a in stars])
        for j,(a,r) in enumerate(zip(stars,dx)):
            mask=np.arange(len(stars))!=j
            z,v,_,_,_=newton(at[mask],dx[mask],vv[mask])
            delta=r-z;sigma=np.sqrt(v+vv[j])
            ref.append(dict(key=k,tab=tab,sn=sn,sense=se,id=ids[a[0]],n=a[5],mag=a[7],dx=delta[0],dy=delta[1],
                        se=sigma,z_e=delta[0]/sigma,z_n=delta[1]/sigma))
        z,v,_,_,_=newton(at,dx,vv)
        scale=55. if tab=='cw' else 40.
        vv=p[2]+v+scale**2
        out.append(dict(key=k,id=s['b_id'],tab=tab,sn=sn,sense=se,t=p[3][0],pfE=p[3][1],pfN=p[3][2],mjd=p[3][3],
            n=p[5],nref=len(stars),east=p[4][0],north=p[4][1],east0=p[4][0]-z[0],north0=p[4][1]-z[1],
            dx=z[0],dy=z[1],mag=p[7],inflation=p[6],var_e=vv,var_n=vv,cov=0.,sigma=np.sqrt(vv)))
    return out,ref,target,flags
def go(keys):
    stats=[];meta=[]
    for k in keys:
        for tab in ('cw','nw'):
            path=F/(k+tab+'.csv')
            if not path.exists():continue
            a,r,v,f=sample(k,tab)
            tag=k+tab
            for key,data in [('mean',a),('refs',r),('detections',v),('flags',f)]:
                if data:save(OUT/(key+'_'+tag+'.csv'),data)
            if a:
                std=np.array([[z['z_e'],z['z_n']]for z in r])
                row=dict(key=k,tab=tab,nraw=f[0]['raw'],n_target=sum(x['n']for x in a),n_seasons=len(a),n_ref=len(r),
                    stars=len(set(x['id']for x in r)),sigma_cv=np.median(abs(std))/.67449,
                    rms_cv=np.mean(std**2)**.5,tail=np.mean(abs(std)>3.),median=np.median([z['sigma']for z in a]))
                stats.append(row);print(row,flush=True)
            else:print('no usable observations',k,tab,f[:1],flush=True)
            meta.append(dict(path=path.name,n=len(a),sha=hashlib.sha256(path.read_bytes()).hexdigest(),service=IRSA,query=path.with_suffix('.adql').name))
    if keys==K:
        assert len(meta)==8
        g=[z for p in sorted(OUT.glob('mean_w??[cn]w.csv'))for z in rd(p)]
        assert len(g)==sum(r['n_seasons'] for r in stats)
        save(OUT/'wise.csv',g);save(OUT/'wise_cv.csv',stats);save(OUT/'wise_files.csv',meta)
if __name__=='__main__':go(sys.argv[1].split(',') if len(sys.argv)>1 else K)
