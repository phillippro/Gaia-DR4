"""Use the older IRSA 2MASS frame as a prediction and sensitivity check.

Identify A and B separately. Exclude both from every astrometric plate.
When the two are on the same scan their frame offset covariance is shared.
Exclude contaminated sources from the reference solution. Report, but do
not default to fitting, a target flagged for confusion or contamination.
"""
from oldfield import motion,times,project,matrix,solve,frame,IRSA
from field import P,F,OUT,rd,save,np,hashlib,Time
D=OUT/'clocks/joint'
def field(k):
    s=next(r for r in rd(P/'targets.csv')if r['key']==k)
    i,j=s['a_id'],s['b_id']
    orig={r['id']:frame(float(r['ra0']),float(r['dec0']))for r in rd(OUT/'clocks/centres.csv')}
    A=orig[i];B=orig[j]
    g=rd((F if k=='w30'else F/'deep')/(k+'_ref.csv'))
    ga={r['source_id']:r for r in rd(P/'data/gaia.csv')}
    ref=[r for r in g if r['source_id']not in (i,j) and r['ruwe'] and float(r['ruwe'])<1.35
        and r['astrometry_origin']=='all_source_astrometry'and int(r['ipd_frac_multi_peak'] or '99')<3
        and r['phot_rp_mean_mag']and 10.<float(r['phot_g_mean_mag'])<20.5
        and r['pmra_error'] and r['parallax_error']]
    return s,A,B,ga,ref
def run(k):
    s,A,B,ga,g=field(k)
    q=rd(F/(k+'tm.csv'))
    target=[next(r for r in q if r['designation']==s[z+'_2mass'])for z in 'ab']
    assert target[0]['jdate']==target[1]['jdate']and target[0]['scan']==target[1]['scan']
    for r in target:
        t=next(v for v in rd(F/'other/2mass_uncertainty.csv')if v['designation']==r['designation'])
        assert all(t[c]==r[c]for c in r.keys()&t.keys())
    d,xyz=times(Time([float(r['jdate']) for r in q],format='jd',scale='utc'))
    def col(x):return np.array([float(r[x]) for r in q])
    pos=project(A,col('ra'),col('dec'))
    matches=[];x=target[0]
    for i,r in enumerate(q):
        if r in target or r['cc_flg']!='000'or r['rd_flg'][0]!='2'or float(r['err_maj'])>.15 or float(r['prox'])<5.:continue
        u,v=motion(A,g,d[i],xyz[i])
        dist=np.linalg.norm(u-pos[i],axis=1)
        j,j2=np.argsort(dist)[:2]
        if dist[j]>650. or dist[j2]<1800.:continue
        V=matrix(r)+np.eye(2)*(v[j]**2+20.**2)
        matches.append((r['designation'],g[j]['source_id'],pos[i]-u[j],V,r['scan']==x['scan']and r['xdate']==x['xdate']))
    assert len(set(t[1] for t in matches))==len(matches)and len(matches)>=4,(k,len(matches))
    X=np.array([t[2]for t in matches]);V=np.array([t[3]for t in matches])
    same=np.array([r[-1]for r in matches]);ix=same if same.sum()>=5 else np.ones(len(same),bool)
    u,v=solve(X[ix],V[ix])
    refs=[]
    for j,(name,source,y,C,sa) in enumerate(matches):
        a,b=solve(X[ix&(np.arange(len(ix))!=j)],V[ix&(np.arange(len(ix))!=j)])
        w=np.linalg.solve(np.linalg.cholesky(C+b),y-a)
        refs.append(dict(key=k,designation=name,id=source,same=int(sa),use=int(ix[j]),dx=y[0],dy=y[1],
                         cv_e=y[0]-a[0],cv_n=y[1]-a[1],z_e=w[0],z_n=w[1]))
    Z=np.array([[r['z_e'],r['z_n']]for r in refs if r['use']])
    floor=30. if np.all(ix==same)else 50.
    # Propagate the same offset in each instrument's own tangent basis.
    W=B[:2]@A[:2].T if k=='w33'else np.eye(2)
    cross=v@W.T
    tab=[]
    for side,r in zip('ab',target):
        ref=B if (side=='b' and k=='w33')else A
        h=q.index(r)
        t0,_=motion(A,[ga[s[side+'_id']]],d[h],xyz[h])
        check=np.linalg.norm(pos[h]-t0[0]);assert check<1100.,(k,check)
        G=np.eye(2)if side=='a'else W
        off=G@u
        m=project(ref,np.array([float(r['ra'])]),np.array([float(r['dec'])]))[0]
        Cov=G@v@G.T+matrix(r)+np.eye(2)*floor**2
        allowed=(r['ph_qual']=='AAA'and r['cc_flg']=='000')
        tab.append(dict(key=k,side=side.upper(),id=s[side+'_id'],name=r['designation'],date=r['xdate'],jd=r['jdate'],t=d[h]/365.25,
            pfE=-ref[0]@xyz[h],pfN=-ref[1]@xyz[h],east=m[0],north=m[1],dx=off[0],dy=off[1],east0=m[0]-off[0],north0=m[1]-off[1],
            var_e=Cov[0,0],var_n=Cov[1,1],cov=Cov[0,1],crossEE=cross[0,0],crossEN=cross[0,1],crossNE=cross[1,0],crossNN=cross[1,1],
            nref=len(matches),n_used=int(sum(ix)),same=sum(same),extra=floor,gate=check,sigma_cv=np.median(abs(Z))/.67449,rms_cv=np.sqrt(np.mean(Z**2)),
            usable=int(allowed),flag=r['cc_flg'],grade=r['ph_qual'],prox=r['prox']))
        print(k,side,len(matches),sum(ix),sum(same),u,np.sqrt(Cov.diagonal()),check,tab[-1]['sigma_cv'],allowed,flush=True)
    return tab,refs
if __name__=='__main__':
    out=[];ref=[];meta=[]
    for k in ['w23','w30','w33']:
        a,b=run(k);out.extend(a);ref.extend(b)
        p=F/(k+'tm.csv')
        meta.append(dict(path=p.name,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),service=IRSA,query=p.with_suffix('.adql').name))
    save(D/'ir_refs.csv',ref);save(D/'infrared.csv',out);save(D/'2mass_files.csv',meta)
