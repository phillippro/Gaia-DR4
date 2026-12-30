"""Bundle the independent reduced measurements from the earlier 19-object survey.
Run once with the sibling multi-host/ tree present. No orbit-derived positions
or wide-orbit posterior densities enter the likelihood.
"""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parents[1]/'multi-host'))
from shortarc import Arc,read,load,YOUNG,REF,OUT,SRC,IN,xy,covariance,state
from scipy.linalg import block_diag
import numpy as np,json,csv,hashlib
def export(k,d):
    p=ROOT/'data'/(k+'.npz')
    d['key']=k
    assert d['C'].shape==(len(d['y']),)*2 and d['H'].shape[0]==len(d['y'])
    assert np.linalg.eigvalsh(d['C']).min()>0
    assert np.isfinite(d['C']).all() and np.linalg.matrix_rank(d['H'])==d['H'].shape[1]
    np.savez_compressed(p,**d)
    tag=np.bincount(d['category'],minlength=8)
    a=dict(key=k,B=tag[0]//2,C=tag[1]//2,Gaia_A=tag[2],Hip_A=tag[3],Gaia_C=tag[4],RV_A=tag[5],RV_B=tag[6],
           nights_B=len(set(d['t'][d['category']==6].astype(int))),contrasts=tag[7],linear=d['H'].shape[1],
           massA=d['ma'],sigmaA=d['sma'],massB=d['mb'],sigmaB=d['smb'],massC=d['mc'],sha256=hashlib.sha256(p.read_bytes()).hexdigest())
    print(a,flush=True)
    return a
def arc(k):
    m=Arc(k)
    n=m.N
    w0=next(r for r in read(OUT/'arcs'/'wide.csv') if r['key']==k)
    x=np.array(json.loads(w0['params']))
    r,v,mu=state(x)
    b=np.r_[x[:2],v[:2]*x[8],x[2],v[2]/np.sqrt(2.*mu/np.linalg.norm(r)),x[6:9],m.outer_z]
    cls=np.zeros(n,int)
    for i,a in enumerate(m.names):cls[getattr(m,a)]=i
    C=block_diag(*m.covs)
    C[m.rv,m.rv]-=m.jitter**2*np.eye(m.nr)
    # Keep the previously assigned .035 mas white Gaia floor. A second
    # unknown grouped error is fitted below in all four primary models.
    d=dict(y=m.y,C=C,H=m.H,t=m.t,tref=REF,ux=m.e,uy=m.u,pf=m.pf,pivot=m.pivot,ma=m.ma,mb=m.mb,mc=m.mc,sma=m.sma,
           smb=m.smb,plx=m.par,cc=m.cc,j0=m.jitter,category=cls,cam=np.array([a['camera'] for a in m.b+m.c]),
           xold=b,yold=m.pred(x),chiold=float(w0['total'])-float(w0['chi_prior']),rv_days=np.zeros(n,int),
           labels=np.array([]),lag=np.zeros(n),ids=m.ga['transit_id'].astype(str))
    return export(k,d)
def gq():
    im=[r for r in read(IN/'gqlup_imaging.csv') if r['role']=='main']
    g=load(SRC/'gqlup_xml.csv')
    v=load(IN/'gqlup_kpic_binned.csv')
    c=np.genfromtxt(SRC/'gqlup_crires.csv',names=True,delimiter=',',comments=None,dtype=None,encoding='utf8')
    assert len(im)==12 and len(c)==2 and len(g)==70
    t=np.r_[np.repeat([float(a['mjd']) for a in im],2),g['mjd_tcb'],v['mjd'],c['mjd'][1]]
    n=len(t)
    cls=np.repeat([0,2,6,7],[2*len(im),len(g),len(v),1])
    lag=np.zeros(n);lag[-1]=c['mjd'][0]
    ux=np.zeros(n);uy=np.zeros(n);pf=np.zeros(n)
    ux[cls==0]=np.tile([1.,0.],len(im));uy[cls==0]=1.-ux[cls==0]
    ux[cls==2]=np.sin(g['psi']);uy[cls==2]=np.cos(g['psi']);pf[cls==2]=g['pf']
    delta=np.diff(c['relative_mps'])
    y=np.r_[np.concatenate([xy(r) for r in im]),g['y'],v['rv_mps'],delta]
    labels=np.unique(v['label']);H=np.zeros((n,len(labels)+5))
    H[cls==2,:5]=np.c_[np.sin(g['psi']),np.cos(g['psi']),np.sin(g['psi'])*g['t'],np.cos(g['psi'])*g['t'],g['tmpl']]
    H[cls==6,5:]=v['label'][:,None]==labels
    rv_days=np.zeros(n,int);rv_days[cls==6]=v['day']
    # A single inter-epoch B minus A velocity difference. The two
    # constituent spectra must not be added again as independent RVs.
    cross=(c['relative_error_mps']**2).sum()+3.*400.**2
    C=block_diag(*[covariance(r) for r in im],np.diag(g['sig']**2),np.diag(v['adjusted_mps']**2),cross)
    d=dict(y=y,C=C,H=H,t=t,tref=REF,ux=ux,uy=uy,pf=pf,pivot=t[cls==0][-1],ma=1.02,mb=30.,mc=0.,sma=.15,smb=12.,
           plx=6.40,cc=np.zeros(2),j0=200.,category=cls,cam=np.array([a['camera'] for a in im]),
           rv_days=rv_days,lag=lag,labels=labels,ids=g['transit_id'].astype(str))
    return export('gqlup',d)
if __name__=='__main__':
    records=[gq()]+[arc(k) for k in YOUNG]
    with open(ROOT/'data'/'inventory.csv','w') as f:
        w=csv.DictWriter(f,list(records[0]));w.writeheader();w.writerows(records)

