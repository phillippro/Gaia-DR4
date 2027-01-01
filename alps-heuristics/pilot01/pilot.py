"""Run: python pilot.py DIRECTORY_WITH_A_epoch.xml_AND_B_epoch.xml"""
import sys,json,hashlib,re
from pathlib import Path
import numpy as np
from astropy.table import Table
from sklearn.tree import DecisionTreeRegressor,export_text
from sklearn.neighbors import KNeighborsRegressor
names=['peak_fraction','outlier_ratio','margin']
def gaia(fn):
    raw=fn.read_bytes()
    assert b'Gaia DR4' in raw
    sid=re.search(rb'name="source_id"[^>]*value="(\d+)"',raw)[1].decode()
    rows=[]; n=0
    for r in Table.read(fn,format='votable'):
        i=np.where(r['used_by_agis_al'].filled(False))[0]
        if not len(i): continue
        n+=len(i)
        def avg(k):return np.average(r[k][i].data,weights=r['centroid_pos_error_al'][i].data**-2)
        rows.append([avg('obs_time_tcb')/864e11,avg('scan_pos_angle'),r['parallax_factor_al'],avg('centroid_pos_al')])
    t,a,f,y=np.array(rows).T
    x,z=np.sin(np.radians(a)),np.cos(np.radians(a))
    X=np.c_[x,z,x*(t-t.mean()),z*(t-t.mean()),f]
    R=np.eye(len(t))-X@np.linalg.pinv(X)
    y=R@y; scale=np.std(y)
    periods=np.geomspace(45,850,96)
    h=t[:,None]*2*np.pi/periods
    M=np.stack([R@(x[:,None]*np.cos(h)),R@(z[:,None]*np.cos(h)),R@(x[:,None]*np.sin(h)),R@(z[:,None]*np.sin(h))],axis=-1)
    Q=np.linalg.qr(M.transpose(1,0,2))[0].reshape(-1,len(t),4)
    print(sid,n,len(t),np.ptp(t),scale,hashlib.sha256(raw).hexdigest())
    return y/scale,R,M,Q,periods

def features(y,s):
    a=np.abs(y)
    top=np.partition(s,-2,axis=1)[:,-2:]
    return np.c_[a.max(1)**2/(a*a).sum(1),a.max(1)/(np.median(a,axis=1)+.01),(top[:,1]-top[:,0])/(top[:,1]+1e-9)]
def clip(y):
    lim=3*1.4826*np.median(abs(y),axis=1,keepdims=True)
    return np.clip(y,-lim,lim)
def source(g,n,seed,stress=False):
    rng=np.random.default_rng(seed)
    y,R,M,Q,P=g
    k=rng.integers(len(P),size=n)
    phase,angle=rng.uniform(0,2*np.pi,(2,n))
    c=rng.uniform(-1,1,n)
    u,v=np.cos(angle),np.sin(angle)
    m,b=np.cos(phase),np.sin(phase)
    coef=np.c_[u*m-v*c*b,v*m+u*c*b,-u*b-v*c*m,-v*b+u*c*m]
    Y=y+np.einsum('ijk,ik->ij',M[:,k].transpose(1,0,2),coef)*rng.uniform(.4,3,(n,1))
    amp=rng.uniform(0,15 if stress else 8,n)*(rng.random(n)<(.65 if stress else .35))
    Y[np.arange(n),rng.integers(len(y),size=n)]+=amp*rng.choice([-1,1],n)
    Y=Y@R
    def scores(V):return np.linalg.norm((V@Q.transpose(1,0,2).reshape(len(y),-1)).reshape(n,-1,4),axis=2)
    s=scores(Y);r=scores(clip(Y)@R)
    def hit(a):return (abs(P[a.argmax(1)]/P[k]-1)<.1).astype(int)
    return features(Y,s),hit(r)-hit(s)
def tree(x,y):
    return DecisionTreeRegressor(max_depth=3,min_samples_leaf=60,random_state=11).fit(x,y)
def learn(g):
    x,y=source(g,1600,10)
    base=tree(x,y)
    # Select the most harmful active leaf using independent stress probes.
    a,b=source(g,800,11,True)
    leaf=base.apply(a)
    risk={int(j):float(b[leaf==j].mean()) for j in np.unique(leaf) if (leaf==j).sum()>=20 and base.predict(a[leaf==j])[0]>0}
    idx=np.arange(len(b))
    if risk:
        bad=min(risk,key=risk.get)
        idx=np.r_[np.where(leaf==bad)[0],np.where(leaf!=bad)[0]]
    def fit(i):
        return tree(np.vstack([x,a[i]]),np.r_[y,b[i]])
    D,E=fit(np.arange(400)),fit(idx[:400])
    for model in [base,D,E]:print(export_text(model,feature_names=names,decimals=4))
    print('probe',risk,'overlap',len(set(idx[:400])&set(range(400))))
    # raw episode retrieval, scaled by source dispersion
    std=x.std(0)
    knn=KNeighborsRegressor(31).fit(x/std,y)
    def policy(X,rng):
        e=E.predict(X)>0
        return np.array([np.zeros(len(X),bool),knn.predict(X/std)>0,X[:,1]>8,D.predict(X)>0,e,rng.permutation(e)])
    return policy
if __name__=='__main__':
    A,B=[gaia(Path(sys.argv[1])/(s+'_epoch.xml')) for s in 'AB']
    policy=learn(A)
    x,y=source(B,1200,12,True)
    print('B check',np.mean(policy(x,np.random.default_rng(3))*y,axis=1))

def simulate(seed,n,cal=False):
    r=np.random.default_rng(seed)
    kind=np.zeros(n,int) if cal else np.repeat([0,1,2],[6000,2000,2000])[r.permutation(n)]
    good=r.random((n,20))<.70
    I=np.arange(n)
    # Conditional injections in observable nights; ensure >=2 usable nights
    good[good.sum(1)<2,:2]=True
    nights=np.argsort(r.random(good.shape)+2*(~good),axis=1)[:,:2]
    starts=r.integers(0,5,(n,2))
    depth=r.uniform(.006,.026,n)
    y=r.normal(0,.005,(n,20,8))+r.normal(0,.0025,(n,20,1))
    y[:,:,1:]+=.35*y[:,:,:-1].copy()
    for j in range(2):
        for h in range(4):
            y[I,nights[:,j],starts[:,j]+h]-=depth*(kind>j)
    spike=r.random(n)<.2
    night=nights[:,0] if "--diagnostic" in sys.argv else np.argmin(r.random(good.shape)+2*(~good),axis=1)
    y[I,night,r.integers(8,size=n)]-=spike*r.uniform(.015,.065,n)
    y[~good]=np.nan
    y=(y-np.nanmedian(y,axis=(1,2))[:,None,None])/.005
    def scan(v):
        s=-np.lib.stride_tricks.sliding_window_view(v,4,axis=2).sum(-1)/2
        s=np.nan_to_num(s,nan=-100)
        peaks=s.max(2)
        top=peaks.argsort(1)[:,-2:][:,::-1]
        vals=peaks[I[:,None],top]
        pos=s.argmax(2)[I[:,None],top]
        two=vals[:,1]>.70*vals[:,0]
        match=(top[:,:,None]==nights[:,None,:])&(abs(pos[:,:,None]-starts[:,None,:])<=2)
        hit=(kind==1+two)&np.where(two,match.any(1).all(1),match[:,0,0])
        return peaks,vals[:,0],hit
    p,s,h=scan(y)
    flat=y.reshape(n,-1)
    med=np.nanmedian(abs(flat),axis=1)
    z=features(np.nan_to_num(flat),p)
    z[:,1]=np.nanmax(abs(flat),1)/(med+.01)
    _,t,k=scan(np.clip(y,-4.4478*med[:,None,None],4.4478*med[:,None,None]))
    mask=policy(z,r)
    return kind,mask,np.where(mask,t,s),np.where(mask,k,h),spike
if __name__=='__main__':
    rows=[]; diff=[]; offset=0 if "--diagnostic" in sys.argv else 1000
    for seed in range(5):
        _,_,sc,_,_=simulate(offset+100+seed,10000,True)
        th=np.quantile(sc,.99,axis=1,method='higher')
        kind,m,s,h,sp=simulate(offset+200+seed,10000)
        det=s>th[:,None]
        hit=h&det
        matched=s>np.quantile(s[:,kind==0],.99,axis=1,method="higher")[:,None]
        for i,name in enumerate('ABCDEF'):
            rows.append([seed,name,th[i],m[i].mean(),det[i,kind==0].mean(),*[hit[i,k].mean() for k in (kind==1,kind==2,kind>0,(kind>0)&sp,(kind>0)&~sp)],(matched[i]&h[i])[kind>0].mean()])
        diff.append(hit[:,kind>0].astype(int))
    import csv
    with open('metrics.csv','w') as out:
        w=csv.writer(out);w.writerow('seed arm threshold trigger fpr single double recall spike clean roc01'.split());w.writerows(rows)
    print(np.array([row[2:] for row in rows]).reshape(5,6,-1).mean(0))
    for j in [0,1,3,5]:
        delta=np.array(diff)[:,4]-np.array(diff)[:,j]
        print('E vs','ABCDEF'[j],delta.mean(1),delta.mean(),(delta>0).sum(),(delta<0).sum())
