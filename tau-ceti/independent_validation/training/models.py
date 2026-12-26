"""Companion-aware external estimators. All angles in microarcseconds."""
from dataclasses import dataclass
from pathlib import Path
import json, math
import numpy as np
import pandas as pd
from extract import HERE,TAU,BASIS,METHODS,read,digest

D=HERE/'inputs'
OUT=HERE/'results'
Y=365.25
EPOCH=2451545.+17.5*Y
P=(160.,385.2,642.)
GRID=np.unique(np.r_[1/np.linspace(.001,.01,721),Y+np.arange(-60,61)/20])
assert len(GRID)==842
BOOT=10000
SEED=12072416
HKEYS=['intercept','G','color','G2']
ZKEYS=['fov']+['row'+str(k) for k in range(1,7)]+['years','ac','zeta','phot']
NTERM=len(HKEYS)+len(ZKEYS)

def load(k,folder=D):
    return read(folder/(k+'.tsv'))

def save(k,t,folder=OUT):
    folder.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(t).to_csv(folder/(k+'.tsv'),sep='\t',float_format='%.14g',index=False)

def dump(k,data):
    OUT.mkdir(exist_ok=True)
    (OUT/(k+'.json')).write_text(json.dumps(data,indent=2,allow_nan=False,default=lambda x:x.item())+'\n')

def close(a,b,tol=1.e-6):
    np.testing.assert_allclose(a,b,atol=tol,rtol=1.e-8)

def interval(x,axis=0):
    return np.quantile(x,[.025,.975],axis=axis)

def rms(a,axis=0):
    return np.sqrt(np.mean(np.square(a),axis=axis))

def project(X):
    q,r=np.linalg.qr(X,mode='reduced')
    if np.min(np.abs(r.diagonal(axis1=-2,axis2=-1)))<1.e-10:
        raise ValueError('Rank-deficient model')
    return q

def residual(X,y):
    q=project(X)
    return y-q@(q.T@y)

def wave(a,periods):
    ang=(2*np.pi*Y/np.atleast_1d(periods)[:,None])*a.year_offset.to_numpy()
    xy=a[['east','north']].to_numpy()
    return np.stack([z*xy[:,j] for z in (np.cos(ang),np.sin(ang)) for j in (0,1)],axis=-1)

def kepler(a,period,e,epoch):
    # Fixed P,e and epoch. Four free Thiele--Innes constants.
    dt=a.year_offset.to_numpy()*Y+(EPOCH-epoch)
    M=2*np.pi*((dt/period+.5)%1.-.5)
    E=M.copy()
    for _ in range(16):
        E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    assert np.max(abs(E-e*np.sin(E)-M))<1.e-11
    xy=a[['east','north']].to_numpy()
    return np.column_stack([z*xy[:,j] for z in (np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E)) for j in (0,1)])

def templates():
    # Pre-Gaia spectroscopic, combined, and literature RV solutions.
    rows=[]
    def add(hip,tag,period,e=0.,epoch=np.nan,source='SB9',K=np.nan):
        rows.append(dict(hip_id=hip,object=tag,period_d=period,e_model=e,Tperi_JD=epoch,
                        basis='Kepler' if e else 'circular',reference=source,K_mps=K))
    add(3693,'zeta And',17.7674,source='SB9 2008')
    add(47508,'omicron Leo',14.498068,source='ORB6 GaA2023')
    add(63613,'delta Mus',423.2,.52,2425945.,'SB9 2018')
    add(87073,'iota1 Sco',190.17,source='SB9 grade 1')
    add(116584,'lambda And',20.5233,source='SB9 2008')
    add(5364,'eta Cet b',407.,source='Trifonov+2014')
    add(5364,'eta Cet c',740.,source='Trifonov+2014')
    for x in load('rv_archive').itertuples():
        if x.pl_orbper>5000:
            continue
        ecc=x.pl_orbeccen if x.hip_id==75458 else 0.
        add(x.hip_id,x.pl_name,x.pl_orbper,ecc,x.pl_orbtper if ecc else np.nan,'NASA 2024-07-18',x.pl_rvamp)
    t=pd.DataFrame(rows)
    assert len(t)==15 and t.hip_id.nunique()==12
    return t

def controls():
    i=load('identities')
    t=load('stellar')
    i=t[t.split.isin(['train','test'])][['source_id','G','color','parallax']].merge(
        i,on='source_id',how='left',validate='one_to_one')
    i=i.merge(load('lick'),on=['hip_id','HD'],how='left',validate='one_to_one')
    assert len(i)==83 and i.chisq.notna().all() and i.hip_id.nunique()==83
    i['eta_Cet']=i.hip_id.eq(5364)
    i['spec_flag']=i.SpType.str.contains(r'SB|\+',na=False)
    i['hip_flag']=i.MultFlag.fillna('').str.strip().ne('')
    i['cepheid']=i.HD.isin([37350,52973,84810,187929])
    i['accel']=i.chisq.gt(5.991)
    i['NSS']=i.DR3_NSS.notna()
    orbit=['SB9','ORB6','planet_archive','eta_Cet']
    caution=['hip_flag','spec_flag','WDS_close','NSS','accel','cepheid']
    i['orbit']=i[orbit].any(axis=1)
    i['warn']=i[caution].any(axis=1)
    i['screened']=~(i.orbit|i.warn)
    i['strict']=i.screened&~i.WDS_any
    i['history']=i.N_RV.notna()
    i['rv_control']=i.history & i.screened
    i['template']=i.hip_id.isin(templates().hip_id)
    i['tier']=np.select([i.orbit,i.warn,i.rv_control],['orbit','caution','screened_RV'],'screened_other')
    i['evidence']=['|'.join(k for k in orbit+caution+['WDS_any','history'] if row[k]) or 'no_hit' for _,row in i.iterrows()]
    assert i.history.sum()==11 and np.all(~i.template|i.orbit)
    return i

def star_features(g,c):
    g=np.asarray(g)-3.31
    return np.stack([np.ones_like(g),g,np.asarray(c)-1.045,g*g],axis=-1)

def visit_features(a,g):
    row=a.row.to_numpy()
    assert np.isin(row,np.arange(1,8)).all()
    z=np.column_stack([2*a.fov-3]+[2.*((row==k)*1.-(row==7)*1.) for k in range(1,7)]+[
        a.year_offset/1.5,a.ac_rate/.7,a.zeta/.2,np.clip(a.g_mag-g,-.15,.15)/.03])
    assert np.isfinite(z).all()
    return z

def orbit_columns(a,rows):
    blocks=[]
    for u in rows.itertuples():
        blocks.append(kepler(a,u.period_d,u.e_model,u.Tperi_JD) if u.e_model else wave(a,u.period_d)[0])
    return np.column_stack(blocks) if len(blocks) else np.empty((len(a),0))

def folds_error(X,fold,g,z):
    # fold[j] is reduced at CCD level with time group j excluded.
    ans=np.empty((len(X),3+z.shape[1]))
    aux=np.column_stack([np.ones(len(X)),z])
    assert fold.shape[:2]==(len(np.unique(g)),len(X))
    for k,gg in enumerate(np.unique(g)):
        train=g!=gg
        F=np.column_stack([fold[k],aux])
        b,_,rank,_=np.linalg.lstsq(X[train],F[train],rcond=None)
        assert rank==X.shape[1]
        ans[~train]=F[~train]-X[~train]@b
    return ans

@dataclass
class Star:
    st: object
    a: pd.DataFrame
    hip: int
    X: np.ndarray
    A: np.ndarray
    y: np.ndarray
    Z: np.ndarray
    H: np.ndarray
    g: np.ndarray
    fold: np.ndarray

    @property
    def sid(self):
        return self.st.source_id

    def held(self,aug=None):
        return folds_error(self.X if aug is None else np.c_[self.X,aug],self.fold,self.g,self.Z)

    def corr(self,beta):
        b=np.asarray(beta)
        return ((b[...,:4]@self.H)[...,None]+b[...,4:]@self.Z.T)

    def fitstat(self,X):
        # First remove stellar astrometry (and known orbital motion, if included).
        # Then remove one signed AL constant to estimate within-star detector slopes.
        n=len(X)
        M=residual(X,np.column_stack([np.ones(n),self.y,self.Z]))
        d=M[:,0]
        al=d@M[:,1:]/(d@d)
        W=M[:,1:]-np.outer(d,al)
        dof=n-X.shape[1]-1
        assert dof>=5 and d@d>1.e-8
        C=W.T@W/dof
        return d@d,al,C

class Pool:
    def __init__(self):
        self.ctrl=controls()
        self.orb=templates()
        self.s=load('stellar').merge(load('counts'),on='source_id',validate='one_to_one')
        self.s=self.s.merge(self.ctrl[['source_id','hip_id','HD','orbit','screened','strict','rv_control',
                    'template','tier','history','warn','WDS_any','accel','SB9','planet_archive']],
                    how='left',on='source_id',validate='one_to_one')
        self.train=np.where(self.s.split=='train')[0]
        self.test=np.where(self.s.split=='test')[0]
        self.all=np.sort(np.r_[self.train,self.test])
        self.tau=int(np.where(self.s.split=='target')[0][0])
        self.pilot=np.where(self.s.split=='pilot')[0]
        self.stars=[]
        tab=load('visits')
        visit={sid:a.reset_index(drop=True) for sid,a in tab.groupby('source_id',sort=False)}
        fold=np.load(D/'folds.npz')['y']
        by=0
        for r in self.s.itertuples():
            a=visit[r.source_id]
            h=star_features(r.G,r.color)
            z=visit_features(a,r.G)
            X=a[BASIS].to_numpy()
            hip=int(r.hip_id) if np.isfinite(r.hip_id) else -1
            A=orbit_columns(a,self.orb[self.orb.hip_id==hip])
            end=by+r.n*r.groups
            u=fold[by:end].reshape(r.groups,r.n,2)
            by=end
            g=a.group.to_numpy()
            assert len(a)==r.n and len(np.unique(g))==r.groups
            self.stars.append(Star(r,a,hip,X,A,a[list(METHODS)].to_numpy(),z,h,g,u))
        assert by==len(fold) and self.s.source_id[self.tau]==TAU
        self.H=np.stack([s.H for s in self.stars])
        assert len(self.train)==58 and len(self.test)==25 and len(self.all)==83
        assert set(self.all)==set(range(83))
        
    def stats(self,cv=True):
        self.info=[]
        self.d2=[]
        self.al=[]
        self.C=[]
        self.E=[]
        self.GG=[]
        for s in self.stars:
            X=s.X
            XA=np.c_[s.X,s.A]
            base=s.fitstat(X)
            joint=s.fitstat(XA) if s.A.shape[1] else base
            self.d2.append([base[0],joint[0]])
            self.info.append([1.,joint[0]/base[0]])
            self.al.append([base[1],joint[1]])
            self.C.append([base[2],joint[2]])
            if cv:
                E=s.held()
                EA=s.held(s.A) if s.A.shape[1] else E
                self.E.append([E,EA])
                self.GG.append([E.T@E/len(E),EA.T@EA/len(EA)])
        self.d2=np.array(self.d2)
        self.info=np.array(self.info)
        self.al=np.array(self.al)
        self.C=np.array(self.C)
        self.GG=np.array(self.GG)
        assert np.all(self.info<=1.+1.e-10)
        return self

    def score(self,beta,idx,mi=0,protected=0):
        # Same batch of fitted models evaluated on each of the listed stars.
        # beta shape (B,nterm) or (nterm,). Output (B,nstar) or (nstar,).
        g=self.GG[idx,protected]
        b=np.asarray(beta)
        const=b[...,:4]@self.H[idx].T
        d=np.zeros(const.shape+(3+len(ZKEYS),))
        d[...,mi]=1.
        d[...,2]=-const
        d[...,3:]=-b[...,None,4:]
        return np.sqrt(np.maximum(0,np.sum((d[...,None,:]@g)[...,0,:]*d,axis=-1)))

def errors(E,s,beta,mi):
    beta=np.asarray(beta)
    return E[:,mi]-(beta[...,:4]@s.H)[...,None]*E[:,2]-beta[...,4:]@E[:,3:].T

