"""Calibrate the earlier 2MASS positions using local Gaia field stars.
The A and B targets are excluded. Never derive coordinates by truncating IDs.
"""
from field import *
from scipy.linalg import block_diag
IRSA='https://irsa.ipac.caltech.edu/TAP/sync'
def prepare(k):
    s=next(r for r in rd(P/'targets.csv')if r['key']==k)
    i,j=s['a_id'],s['b_id'];orig=get_origins();A=orig[i];B=orig[j]
    g=rd(F/(k+'_ref.csv'))
    ga={x['source_id']:x for x in rd(D/'gaia.csv')}
    ref=[r for r in g if (r['source_id'] not in (i,j) and r['ruwe'] and float(r['ruwe'])<1.35 and r['astrometry_origin']=='all_source_astrometry'
         and int(r['ipd_frac_multi_peak'] or '99')<3 and r['phot_rp_mean_mag'] and
         10.<float(r['phot_g_mean_mag'])<20.5 and r['pmra_error'] and r['parallax_error'])]
    return s,A,B,ref,ga
def times(t):
    # Time coordinate relative to J2017.5 as used in the Gaia fits.
    sun=get_body_barycentric('earth',t,ephemeris='builtin').xyz.to_value(u.au).T
    return t.tcb.jd-(2455197.5+7.5*365.25),sun
def motion(A,g,T0,sun):
    # Three-dimensional first-order propagation with the star's
    # own local basis for proper motion and the annual parallax term.
    f=lambda x:np.array([float(r[x])for r in g])
    basis=np.array([frame(float(r['ra']),float(r['dec']))for r in g])
    m=f('pmra')[:,None]*basis[:,0]+f('pmdec')[:,None]*basis[:,1]
    x=MAS*basis[:,2]+T0/365.25*m-f('parallax')[:,None]*sun
    y=x@A.T
    if 'ra_error' not in g[0]:
        assert len(g)==1
        return MAS*y[:,:2]/y[:,2,None],None
    e=np.sqrt(f('ra_error')**2+f('dec_error')**2+(T0/365.25)**2*(f('pmra_error')**2+f('pmdec_error')**2)+f('parallax_error')**2)
    return MAS*y[:,:2]/y[:,2,None],e
def matrix(v):
    major,minor,theta=[float(v[z])for z in ('err_maj','err_min','err_ang')]
    a=np.deg2rad(theta)
    U=np.array([[np.sin(a),np.cos(a)],[np.cos(a),-np.sin(a)]])
    return U@np.diag([(1.e3*major)**2,(1.e3*minor)**2])@U.T
def solve(x,V):
    # Weak regularization of the plate offset. Each 2D outlier
    # contributes one bounded score across the two components.
    W=np.linalg.inv(V)
    w=np.ones(len(x))
    for _ in range(6):
        A=w[:,None,None]*W
        C=np.linalg.inv(A.sum(axis=0)+np.eye(2)/200.**2)
        y=C@np.einsum('ijk,ik->j',A,x)
        d=x-y
        r=np.sqrt(np.einsum('ij,ijk,ik->i',d,W,d))
        w=np.minimum(1.,2.15/np.maximum(1.e-8,r))
    return y,C
def run(k):
    s,A,B,g,ga=prepare(k)
    q=rd(F/(k+'tm.csv'))
    target,=[o for o in q if o['designation']==s['b_2mass']]
    duplicate,=[r for r in rd(F/'ps2mas.csv')if r['designation']==target['designation']]
    assert all(abs(float(target[p])-float(duplicate[p]))<1.e-8 for p in ('ra','dec','jdate','j_m','k_m'))
    assert target['cc_flg']=='000' and target['ph_qual']=='AAA'
    d,xyz=times(Time([float(r['jdate']) for r in q],format='jd',scale='utc'))
    def col(x):return np.array([float(r[x]) for r in q])
    pos=project(A,col('ra'),col('dec'));h=q.index(target)
    p0,_=motion(A,[ga[s['b_id']]],d[h],xyz[h])
    # A generous identity check, independent of residuals in different orbit models.
    check=np.linalg.norm(pos[h]-p0[0])
    assert check<1000.,(k,check)
    matches=[]
    for i,r in enumerate(q):
        if r['cc_flg']!='000' or r['rd_flg'][0]!='2' or float(r['err_maj'])>.15 or float(r['prox'])<5.:continue
        if i==h:continue
        u,v=motion(A,g,d[i],xyz[i])
        dist=np.linalg.norm(u-pos[i],axis=1)
        j,j2=np.argsort(dist)[:2]
        if dist[j]>650 or dist[j2]<1800:continue
        V=matrix(r)+np.eye(2)*(v[j]**2+20.**2)
        matches.append((r['designation'],g[j]['source_id'],pos[i]-u[j],V,r['scan']==target['scan'] and r['xdate']==target['xdate']))
    assert len(set(o[1] for o in matches))==len(matches) and len(matches)>=4,(k,len(matches))
    xxx=np.array([o[2]for o in matches]);cov=np.array([o[3]for o in matches]);same=np.array([o[-1]for o in matches])
    ix=same if same.sum()>=5 else np.ones(len(same),bool)
    u,v=solve(xxx[ix],cov[ix])
    refs=[]
    for j,(designation,source,y,C,id_) in enumerate(matches):
        ii=ix&(np.arange(len(ix))!=j)
        a,b=solve(xxx[ii],cov[ii])
        w=np.linalg.solve(np.linalg.cholesky(C+b),y-a)
        refs.append(dict(key=k,designation=designation,id=source,same=int(id_),use=int(ix[j]),dx=y[0],dy=y[1],
                         cv_e=y[0]-a[0],cv_n=y[1]-a[1],z_e=w[0],z_n=w[1]))
    Z=np.array([[r['z_e'],r['z_n']]for r in refs if r['use']])
    f=30. if np.all(ix==same)else 50.
    # Extra common uncertainty for the infrared photocentre/reference tie.
    V=matrix(target)+v+np.eye(2)*f**2
    result=dict(key=k,id=s['b_id'],name=s['b_2mass'],date=target['xdate'],jd=target['jdate'],t=d[h],pfE=-A[0]@xyz[h],pfN=-A[1]@xyz[h],
        east=pos[h,0],north=pos[h,1],dx=u[0],dy=u[1],east0=pos[h,0]-u[0],north0=pos[h,1]-u[1],var_e=V[0,0],var_n=V[1,1],cov=V[0,1],
        nref=len(matches),n_used=int(sum(ix)),same=sum(same),extra=f,gate=check,sigma_cv=np.median(abs(Z))/.67449,rms_cv=np.sqrt(np.mean(Z**2)))
    print(k,len(matches),sum(ix),sum(same),u,np.sqrt(np.diag(V)),check,result['sigma_cv'],result['rms_cv'],flush=True)
    return result,refs
def main():
    out=[];ref=[];meta=[]
    for k in K:
        a,b=run(k);out.append(a);ref+=b
    for fn in ['ps2mas']+[k+'tm' for k in K]:
        p=F/(fn+'.csv')
        meta.append(dict(path=p.name,sha=hashlib.sha256(p.read_bytes()).hexdigest(),service=IRSA,query=p.with_suffix('.adql').name))
    save(OUT/'ir_refs.csv',ref);save(OUT/'infrared.csv',out);save(OUT/'2mass_files.csv',meta)
if __name__=='__main__':main()
