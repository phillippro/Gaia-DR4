"""Two direct location diagnostics for the 2.35 d dimming of TIC 20375215.
(i) Total lost flux in the SPOC mask compared with the 3x3 core nearest B.
(ii) Fit separately normalized sources, including every other catalogue
entry within 55 arcseconds. Include fits with one depth per sector.
"""
from tri_local import *
from itertools import combinations
from scipy.stats import chi2
CHAR='ABCDEF'
def positions(s,v):
    stars={u['source_id']:u for u in rd(D/'field/n14sky.csv')}
    ids='5452634262730082176 5452634194009210112 5452634262730081792 5452634228370371584 5452634262728573568 5452634224072930304'.split()
    t=next(a for a in rd(F/'times.csv')if a['key']=='w14'and int(a['seg'])==s)
    yr=(.5*(float(t['t0'])+float(t['t1']))-2451545.)/365.25+2000.-2017.5
    pt=stars[ids[0]]
    dec=float(pt['dec'])
    dist=[]
    for sid,r in stars.items():
        e=(float(r['ra'])-float(pt['ra']))*np.cos(dec*np.pi/180)*3600.
        n=(float(r['dec'])-dec)*3600.
        dx,dy=(float(r['pmra'] or 0)+9.948),(float(r['pmdec']or 0)+74.913)
        if sid==ids[0]:dx=dy=0.
        if np.hypot(e,n)<55.:
            assert sid in ids
            dist.append([ids.index(sid),e+yr*dx*.001,n+yr*dy*.001])
    assert len(dist)==6
    m=v['m'].T*3600.
    x=np.array(sorted(dist))[:,1:]
    xy=x@np.linalg.inv(m)
    assert np.max(abs(xy[:4]+v['sky'][0]-v['sky']))<.002
    return xy,x
def slices(s,tag,code):
    with np.load(S0/'slices'/f'{s}_{tag}_{code}.npz')as f:v={k:f[k]for k in f.files}
    fun,a=anchor(s,v)
    xy,sky=positions(s,v)
    T=fun(xy,'anchored')/a['frac']
    units=1.e6/v['F0']
    raw=v['observed']*units
    simp=v['null']*units
    M=v['mask'];xx,yy=np.rint(v['sky'][1]).astype(int)
    core=(abs(X-xx)<=1)&(abs(Y-yy)<=1)
    S0raw=raw[M].sum();B0raw=raw[core].sum()
    s1=simp[:,M].sum(1);s2=simp[:,core].sum(1)
    a0=T[:,M].sum(1);b0=T[:,core].sum(1)
    bet=b0/a0
    k=bet[1]
    assert k>bet[0]+.45,(s,k,bet)
    # SAP and the B core may overlap. Use the measured difference
    # of sums, propagate this same overlap through every null.
    d0=S0raw-B0raw/k
    cn=s1-s2/k
    y0=v['y']*units;wn=v['w']/v['w'].sum()
    r=y0[:,M].sum(1)-y0[:,core].sum(1)/k
    u=wn*(r-d0)
    assert abs(u.sum())<.000001
    dev=u@u*len(u)/(len(u)-1.)
    out=dict(seg=s,tag=tag,clock=code,SAP=S0raw,Bcore=B0raw,SAPstd=s1.std(),Bstd=s2.std(),ratioA=bet[0],ratioB=k,covered=a0[1],coreB=b0[1],
         expectA=S0raw*bet[0],expectB=S0raw*k,contrast=d0,err=cn.std(),errEvent=np.sqrt(dev))
    # Alternate fit to the full shape with regularized noise and sky
    # gradients, fit one common or five independent normalizations.
    C=v['cov']*units**2
    C=.75*C+.25*np.diag(C.diagonal())
    pref=np.linalg.cholesky(C)
    w=solve_triangular(pref,EYE,lower=True)
    Q=np.linalg.qr(w@PLANE)[0];w-=Q@(Q.T@w)
    X0=T@w.T
    mat=simp@w.T@X0.T
    norm=(X0*X0).sum(1)
    # Rescale all with the largest measured off-phase excess.
    err=max(1.,max(mat.std(0)/np.sqrt(norm)))
    y=X0@(w@raw)/err**2
    norm/=err**2
    # Spatial separation of shifted source templates.
    return dict(summary=out,c=cn,event=u,area=a0,y=y,k=norm,sky=sky,cross=X0@X0.T/err**2)
def job(label):
    tag,code=label
    d=[slices(s,tag,code)for s in SECS];f=F/'located'
    save(f/f'core_{tag}_{code}.csv',[a['summary']for a in d])
    rows=[]
    rs=np.random.default_rng(872194)
    for name,g in [('all',d),('early',d[:3]),('late',d[3:])]:
        w=np.array([1./s['c'].var()for s in g]);w/=w.sum()
        base={k:sum(a['summary'][k]*u for a,u in zip(g,w))for k in ['SAP','expectA','expectB','Bcore','contrast']}
        n=32768
        off=sum(a['c'][rs.integers(len(a['c']),size=n)]*u for a,u in zip(g,w))
        signs=sum(rs.choice([-1.,1.],(n,len(a['event'])))@a['event']*u for a,u in zip(g,w))
        base.update(offse=off.std(),bootse=signs.std(),offp=(1.+sum(off>=base['contrast']))/(n+1.),bootp=(1.+sum(signs>=base['contrast']))/(n+1.))
        nu=np.stack([a['y']for a in g]);de=np.stack([a['k']for a in g]);xy=np.stack([a['sky']for a in g]).mean(0)
        for width in (50.,150.,300.,900.):
            z1=measure(nu.sum(0),de.sum(0),width);z2=measure(nu,de,width).sum(0)
            for j,h in enumerate(CHAR):
                rows.append(dict(tag=tag,clock=code,subset=name,host=h,width=width,**base,east=xy[j,0],north=xy[j,1],
                    delta1=z1[0]-z1[j],delta5=z2[0]-z2[j],est=nu[:,j].sum()/de[:,j].sum(),se=1./np.sqrt(de[:,j].sum())))
    save(f/f'contrast_{tag}_{code}.csv',rows)
    print(tag,code,[(r['host'],round(r['delta1'],2),round(r['delta5'],2)) for r in rows if r['width']==300 and r['subset']=='all'])
if __name__=='__main__':
    idx=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
    job((sys.argv[1].split(',')[idx//2],[0,65][idx%2]))
