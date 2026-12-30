"""Cross-identify the bright components in the Hipparcos-2 release.

Interpolate no catalogue measurements. Reconstruct abscissae once from
the signed 2014 residuals and record the accepted rows in the local frame.
"""
from select_list import *
import json,math,sys,hashlib,zipfile
import numpy as np
from scipy.spatial import cKDTree
from pathlib import Path
RAW=S.parents[3]/'dwarfs'
CAT=RAW/'astrometry/catalog/hip2.dat'
X=P/'hip';FRAME=S.parent/'multi-host/input/source/frame.json'
SOURCE=S/'extended/ancillary/hip/source.txt'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb')as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
    return h.hexdigest()
def matrix(x,y):
    s,c=np.sin(x),np.cos(x);b,a=np.sin(y),np.cos(y)
    return np.array([[-s,c,0.],[-b*c,-b*s,a],[a*c,a*s,b]])
def vec(t,k):return np.array([float(t[j])for j in k.split()])
def candidates():
    # Propagate the Hipparcos unit vector to the Gaia reference epoch using
    # the Hipparcos proper motion. A residual below 1 arcsec is a candidate
    # match only. Both the second-closest and Gaia-backward test are saved.
    v=np.loadtxt(CAT,skiprows=1,usecols=(0,1,4,5,6,7,8,9,10,11,14))
    hip,kind,x,y,pi,pm,pn,se,sn,sp,n=v.T
    c=np.cos(x);s=np.sin(x);a=np.cos(y);b=np.sin(y)
    t=26.25*math.pi/(180.*3600.e3)
    cart=np.c_[a*c-t*(s*pm+c*b*pn),a*s+t*(c*pm-s*b*pn),b+t*a*pn]
    unit=cart/np.linalg.norm(cart,axis=1)[:,None]
    search=cKDTree(unit)
    cats={r['source_id']:r for r in rd(P/'input'/'perspective.csv')}
    rows=[]
    for r in rd(P/'targets.csv'):
        for j in ('a','b'):
            sid=r[j+'_id'];z=cats[sid]
            a,d=np.deg2rad(vec(z,'ra dec'));T=matrix(a,d)
            dist,i=search.query(T[2],2);k=i[0]
            F=T@matrix(x[k],y[k]).T;off=F[:2,2]/F[2,2]*(3.6e6*180/math.pi)
            back=np.linalg.norm(off+26.25*vec(z,'pmra pmdec'))
            L=dist*206264806.247
            row=dict(key=r['key'],label=r['label_A'if j=='a'else 'name'],role=j.upper(),id=sid,mag=z['phot_g_mean_mag'],
                hip=int(hip[k]),sol=int(kind[k]),sep=L[0],back=back,next=L[1],dpar=float(z['parallax'])-pi[k],epar=sp[k],n=int(n[k]),
                candidate=int(min(L[0],back)<1000. and max(L[0],back)<3500. and L[1]>1.e4))
            rows.append(row)
    assert len(rows)==68
    save(X/'matches.csv',rows)
    return [r for r in rows if r['candidate']]
def extract(path,rows):
    url,size,code=SOURCE.read_text().splitlines()
    assert sha(path)==code and path.stat().st_size==int(size.split()[0])
    with zipfile.ZipFile(path)as z:
        for r in rows:
            n=r['hip'];name='H%06d.d'%n
            p=z.read('ResRec_JavaTool_2014/H%03d/%s'%(n//1000,name))
            f=X/name
            if f.is_file():assert f.read_bytes()==p
            else:f.write_bytes(p)
    (X/'source.txt').write_text(SOURCE.read_text())
def normal(x):
    B=np.c_[x[:,3],x[:,4],x[:,2],x[:,1]*x[:,3],x[:,1]*x[:,4]]
    return np.linalg.norm(np.linalg.qr(B/x[:,6,None])[0].T@(x[:,5]/x[:,6]))
def process(rows,cats=None):
    ref=json.loads(FRAME.read_text())
    if cats is None:cats={r['source_id']:r for r in rd(P/'input'/'perspective.csv')}
    summary=[];obs=[]
    for item in rows:
        n=item['hip'];path=X/('H%06d.d'%n)
        if not path.exists():continue
        head=path.read_text().splitlines()
        a=head[6][1:].split();b=head[8][1:].split()
        x=np.loadtxt(path)
        if int(a[0])!=n or int(a[2])!=len(x)or int(b[3])!=len(x):
            if X==P/'hip':raise ValueError((n,len(x),a,b))
            print('skip inconsistent Hipparcos header',n,len(x),a,b);continue
        keep=x[:,6]>0.
        if int(b[4])!=np.sum(~keep):
            if X==P/'hip':raise ValueError((n,b[4],sum(~keep)))
            print('skip inconsistent Hipparcos rejected count',n);continue
        s=dict(**item,used=keep.sum(),rejected=(~keep).sum(),norm0=normal(x),norm=normal(x[keep]),signature=sha(path))
        summary.append(s)
        if a[4]not in ('5','7'):continue
        ra,dec,pi,pm,pn=map(float,head[10][1:].split()[:5])
        g=cats[item['id']]
        A=matrix(*np.deg2rad(vec(g,'ra dec')))
        R=A@matrix(*np.deg2rad([ra,dec])).T
        y=R[:2,2]/R[2,2]*206264806.247
        s.update(px=pi,pmx=pm,pmy=pn)
        epoch=x[:,1];U,V=R[:2,:2]@x[:,3:5].T
        z=x[:,5]+x[:,2]*pi+epoch*(x[:,3]*pm+x[:,4]*pn)+U*y[0]+V*y[1]
        dc=np.zeros(len(z))
        if a[4]=='7':
            # Original Hipparcos acceleration convention. The uncoupled
            # position alternative is kept to audit the later reduction.
            px,py=map(float,head[10][1:].split()[10:12])
            motion=x[:,3]*px+x[:,4]*py
            z+=.5*(epoch*epoch-.81)*motion
            dc=.405*motion
            s.update(ax=px,ay=py)
        def offset(k):
            f=ref[k];E=np.array([A[1],-A[0]])
            o=E@f['orientation_mas'];m=E@f['spin_masyr']
            return z-(x[:,2]*f['plx_offset']+U*(o[0]+m[0]*epoch)+V*(o[1]+m[1]*epoch))
        grp='bright'if float(g['phot_g_mean_mag'])<6. else 'mid'
        y0=offset(grp);other=offset('all')
        for j,row in enumerate(x):
            obs.append(dict(key=item['key'],role=item['role'],hip=n,i=j,frame=grp,accepted=int(keep[j]),orbit=int(row[0]),
              year=epoch[j],t=(epoch[j]-26.25)*365.25,pf=row[2],u=U[j],v=V[j],y=y0[j],global_y=other[j],uncal=z[j],s=abs(row[6]),res=row[5],unshift=dc[j]))
    if summary:save(X/'summary.csv',summary,names=list(dict.fromkeys(j for r in summary for j in r)))
    if obs:save(X/'series.csv',obs)
    print('processed',len(summary),len(obs))
def main():
    X.mkdir(exist_ok=True)
    rows=candidates()
    for r in rows:print(r['key'],r['label'],r['role'],r['hip'],r['sol'],*(round(r[z],1)for z in ('sep','back','dpar','epar')),flush=True)
    if len(sys.argv)>1:extract(Path(sys.argv[1]),rows)
    process(rows)
if __name__=='__main__':main()
