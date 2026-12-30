"""Within-instrument activity tracers on native wavelength pixels.
Raw ratios are not calibrated Mount Wilson S or physical chromospheric
luminosities. Retain independent Ca H and K controls and line wings.
"""
from select_list import *
import numpy as np,hashlib,sys
F=P/'spectra14'
def mad(y):
    return 1.4826022*np.median(abs(y-np.median(y)))
def extract(x,y,e,m):
    def band(c,width,tri=False):
        lo,hi=np.searchsorted(x,[c-width,c+width])
        i=np.arange(lo,hi)[m[lo:hi]]
        h=np.abs(x[i]-c)/width
        k=np.maximum(0.,1.-h) if tri else np.maximum(0.,np.minimum(1.,.5+(.5-h)*width/np.median(np.diff(x[i]))))
        assert k.sum()>4.
        k/=k.sum()
        z=k@y[i]
        # Formal error when supplied, else a local high-frequency estimate.
        err=np.sqrt((k*k)@(e[i]**2)) if np.isfinite(e[i]).all()else 0.
        sig=mad(np.diff(y[i],n=2))/np.sqrt(6.)
        E=max(err,sig*np.linalg.norm(k))
        return z,E
    V=band(3901.070,20.);R=band(4001.070,20.)
    K=band(3933.664,1.09,True);H=band(3968.470,1.09,True)
    L=band(6550.87,10.75);U=band(6580.31,8.75)
    H1=band(6562.808,1.60);H2=band(6562.808,.60)
    Hb=band(4861.33,1.60);B=band(4850.,8.);C=band(4874.,8.)
    N1=band(5889.951,.50);N2=band(5895.924,.50)
    D1=band(5878.,8.);D2=band(5908.,8.)
    out={}
    def ratio(k,A,B):
        F=sum(q[0] for q in A);G=sum(q[0]for q in B)
        out[k]=F/G*len(B)/len(A)
        out['e'+k]=abs(out[k])*np.sqrt(sum(q[1]**2 for q in A)/F**2+sum(q[1]**2 for q in B)/G**2)
    ratio('hk',[K,H],[V,R]);ratio('k',[K],[V]);ratio('h',[H],[R]);ratio('blue',[V],[R])
    ratio('ha',[H1],[L,U]);ratio('hac',[H2],[L,U]);ratio('hb',[Hb],[B,C]);ratio('na',[N1,N2],[D1,D2])
    # Same centering but offset line controls either side of the cores.
    ratio('hk2',[band(3931.164,1.09,True),band(3970.970,1.09,True)],[V,R])
    return out
def run(full):
    rows=rd(F/('measured.csv'if full else 'partial.csv'))
    prim={r['src']:r for r in rd(P/'esovel/velocities.csv')}
    out=[]
    for r in rows:
        u=prim[r['src']];p=F/'windows'/(u['src']+'.npz')
        assert hashlib.sha256(p.read_bytes()).hexdigest()==r['windowSHA']
        with np.load(p)as d:
            x,y,e,m,el,cen=(d[k].astype(bool if k=='ok'else float)for k in ('w','f','e','ok','el','vel'))
        vel=float(u['rv'])*.001
        if abs(vel-cen)>2.:vel=cen
        w=x*(1.+cen/299792.458)/(1.+vel/299792.458)
        t={k:u[k]for k in ('src','key','cfg','bjd','rv','issue','err','berv','bis','fwhm','contrast','snr')}
        t.update(qc=r['qc'],age=r['wave_days'],**extract(w,y,e,m))
        if u['cfg']=='ESP':t.update({'el_'+k:v for k,v in extract(w,el,np.full(len(el),np.nan),m&np.isfinite(el)).items()})
        t.update({'fix_'+k:v for k,v in extract(x,y,e,m).items()})
        out.append(t)
    assert len(out)==len(rows)
    save(F/('indices.csv'if full else 'probe.csv'),out,list(dict.fromkeys(k for r in out for k in r)))
    for k in ['H1','H2','H3','H4','ESP']:
        g=[r for r in out if r['key']=='w14'and r['cfg']==k]
        if g:
            print(k,len(g),'HK,HA,sig HK',[(round(np.median([r[m]for r in g]),4),round(mad(np.array([r[m]for r in g])),4))for m in ['hk','ha','ehk']])
if __name__=='__main__':run('full'in sys.argv)
