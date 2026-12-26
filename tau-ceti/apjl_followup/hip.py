"""Audit the ESA Hipparcos-2 interactive export and the original consortium data.

The reductions share measurements. Never combine their likelihoods.
The main Hipparcos check uses only unambiguous records from the ESA export.
"""
from paths import *
from kepler import pal,constants
import io,re,zipfile,hashlib
from scipy.linalg import solve_triangular
from functools import lru_cache
from types import SimpleNamespace
URL='https://www.cosmos.esa.int/documents/532822/6470227/ResRec_JavaTool_2014.zip/a58ad12e-cffb-f959-0ed5-2ae26899f61a?t=1631109433177&download=true'
PIN='db850403b396ebfa493a5f457530edfac2c2fab33ad2c8795eb70c0e5a828b59'
def obtain():
    z=TMP/'hip2java.zip'
    assert sha(z)==PIN
    root=RAW/'hip2'
    root.mkdir(exist_ok=True)
    with zipfile.ZipFile(z) as archive:
        for h in out('orbits').HIP.unique():
            name='H%06d'%h
            path='ResRec_JavaTool_2014/'+name[:4]+'/'+name+'.d'
            assert archive.getinfo(path).file_size<50000
            (root/(name+'.d')).write_bytes(archive.read(path))
def hip2(h):
    path=RAW/'hip2'/('H%06d.d'%h)
    contents=path.read_text()
    text=contents.splitlines()
    rules=text[6][1:].split()
    n=int(rules[2])
    assert int(rules[0])==h and rules[4]=='5'
    nob,nr=map(int,text[8][1:].split()[-2:])
    d=pd.read_csv(io.StringIO(contents),comment='#',sep=r'\s+',names='IORB EPOCH PARF CPSI SPSI RES SRES'.split())
    assert len(d)==n
    used=d.SRES>0
    count=int((~used).sum())
    z=d[used]
    X=np.c_[z.CPSI,z.SPSI,z.CPSI*z.EPOCH,z.SPSI*z.EPOCH,z.PARF]
    s=z.SRES.values
    v=z.RES.values
    grad=np.linalg.norm(X.T@(v/s**2))
    shift=np.max(abs(np.linalg.lstsq(X/s[:,None],v/s,rcond=None)[0]))
    valid=(n==nob) and (nr==count) and grad<.5
    info=dict(HIP=h,sha256=sha(path),F2=float(rules[6]),NRES=n,NOB=nob,NR=nr,negative_or_zero=count,
      omitted=' '.join(map(str,1+np.flatnonzero(~used))),gradient=grad,shift_mas=shift,accepted=valid)
    z=z.assign(e=z.CPSI,n=z.SPSI,p=z.PARF,mu_e=z.CPSI*z.EPOCH,mu_n=z.SPSI*z.EPOCH,
               residual=z.RES*1e3,error=z.SRES*1e3,ordinal=z.index+1,dt=z.EPOCH,corr=0.,consortium='H2')
    return info,z
def hip1(h):
    # IA3..IA7 are derivatives w.r.t. position, parallax and proper motion.
    # Lower case f/n identify rejected FAST/NDAC records.
    path=RAW/('hip1_'+str(h)+'.html')
    text=path.read_text()
    def ih(i):return int(re.search(r'IH%d\s*:\s*(\d+)'%i,text)[1])
    assert ih(1)==h and ih(8)==5
    lines=[t for t in text.splitlines() if re.match(r'\s*\d+\|[FNfn]\|',t)]
    assert len(lines)==ih(9)
    d=pd.read_csv(io.StringIO('\n'.join(lines)),sep='|',
                   names='IORB consortium e n p mu_e mu_n residual error corr'.split())
    d['ordinal']=d.index+1
    d=d[d.consortium.isin(['F','N'])].copy()
    d['dt']=(d.e*d.mu_e+d.n*d.mu_n)/(d.e**2+d.n**2)
    d[['residual','error']]*=1e3
    assert np.isfinite(d.dt).all() and abs(d.dt).max()<2 and (d.error>0).all()
    assert (d.groupby('IORB').size()<=2).all()
    d['corr']=pd.to_numeric(d['corr'],errors='coerce')
    return d
def matrix(d):
    X=d[['e','n','mu_e','mu_n','p']].to_numpy()
    err=d.error.to_numpy()
    t=(d.dt.to_numpy()+1991.25-2017.5)*Y
    g=d.IORB.to_numpy()
    y=d.residual.to_numpy()
    W=np.diag(1./err)
    if not (d.consortium=='H2').all():
        for k in np.unique(g):
            ix=np.flatnonzero(g==k)
            if len(ix)==1:continue
            assert len(ix)==2 and d.consortium.iloc[ix].nunique()==2
            v=d['corr'].to_numpy()[ix]
            assert np.isfinite(v).all() and np.isclose(*v) and abs(v[0])<1
            C=np.outer(err[ix],err[ix])*np.array([[1.,v[0]],[v[0],1.]])
            W[np.ix_(ix,ix)]=np.linalg.inv(np.linalg.cholesky(C))
    return SimpleNamespace(d=d,X=X,y=y,err=err,t=t,g=g,W=W)
@lru_cache(None)
def catalogue():return out('hip_audit').set_index('HIP')
@lru_cache(None)
def mission(h,version='primary'):
    if version=='primary':version='Hip2' if catalogue().loc[h,'accepted'] else 'Hip1'
    if version=='Hip2':
        info,d=hip2(h)
        assert info['accepted']
    else:
        assert version=='Hip1'
        d=hip1(h)
    a=matrix(d)
    a.version=version
    return a
def geometry(h,r):
    A=pal(h.t,h.X,r.P,r.e,r.t0)
    return A,A@constants(r)
def summarize(a,r):
    A,x=geometry(a,r)
    X,y,W,g=a.X,a.y,a.W,a.g
    z=np.c_[y,x]
    b=np.linalg.lstsq(W@X,W@z,rcond=None)[0]
    u,v=(z-X@b).T
    vs=W@v
    us=W@u
    scale=(vs@us)/(vs@vs)
    se=1./np.linalg.norm(vs)
    h=np.empty((len(g),3))
    for j in np.unique(g):
        keep=g!=j
        w=W[np.ix_(keep,keep)]
        coef=np.linalg.lstsq(w@X[keep],w@z[keep],rcond=None)[0]
        r0,r1=(z[~keep]-X[~keep]@coef).T
        F=np.c_[X,x]
        c=np.linalg.lstsq(w@F[keep],w@y[keep],rcond=None)[0]
        h[~keep]=np.c_[r0,r0-r1,y[~keep]-F[~keep]@c]
    cv=np.sqrt(np.average(h*h,axis=0,weights=1/a.err**2))
    rec=dict(label=r.label,HIP=r.HIP,selection=a.version,primary=(a.version==mission(r.HIP).version),
       n=len(y),groups=len(np.unique(g)),scale=scale,se=se,delta_chi2=2*(vs@us)-vs@vs,delta_scaled=(scale/se)**2,
       baseline=cv[0],fixed=cv[1],signed=cv[2],gain_fixed=cv[0]-cv[1],gain_signed=cv[0]-cv[2],
       y_chisq=us@us,template_chisq=vs@vs,cross=vs@us)
    residuals=dict(label=r.label,HIP=r.HIP,version=a.version,year=a.t/Y+2017.5,group=g,ordinal=a.d.ordinal.values,
            y=u,sigma=a.err,template=v,free=scale*v,e0=h[:,0],e1=h[:,1],es=h[:,2])
    return rec,pd.DataFrame(residuals)
def main():
    import sys
    if '--extract' in sys.argv:obtain()
    rows=[];frames=[]
    audits=[]
    for h in sorted(out('orbits').HIP.unique()):
        rec,_=hip2(h)
        rec['hip1_used']=len(hip1(h))
        audits.append(rec)
    t=save('hip_audit',audits)
    print(t[['HIP','NRES','NOB','NR','omitted','gradient','shift_mas','accepted']].round(4).to_string(index=False))
    for r in out('orbits').itertuples():
        for version in ['Hip1','Hip2']:
            if version=='Hip2' and not catalogue().loc[r.HIP,'accepted']:continue
            z,df=summarize(mission(r.HIP,version),r)
            rows.append(z)
            if z['primary']:frames.append(df)
    t=save('hip_models',rows)
    save('hip_residuals',pd.concat(frames,ignore_index=True),15)
    print(t[t.primary][['label','selection','n','scale','se','delta_chi2','gain_fixed']].round(3).to_string(index=False))
    assert set(t[t.primary].label)==set(out('orbits').label)
if __name__=='__main__':main()
