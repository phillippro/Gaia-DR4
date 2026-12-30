"""Refit either host, with identical scan dates, wide orbits and shared parallax."""
from joint import *
from scipy.stats import qmc
from scipy.signal import find_peaks
def basis(p):
    a,i,O,f=p
    u,v=cos(f),-sin(f)
    x,y=cos(i)*sin(f),cos(i)*cos(f)
    return a*np.array([cos(O)*u-sin(O)*x,cos(O)*v-sin(O)*y,
                      sin(O)*u+cos(O)*x,sin(O)*v+cos(O)*y,
                      sin(i)*sin(f),sin(i)*cos(f)])

def from_sky(c):
    xy=c[:4].reshape(2,2)
    u,s,v=np.linalg.svd(xy)
    u[:,1]*=np.linalg.det(u)
    v[1,:]*=np.linalg.det(v)
    a=s[0]
    return np.array([a,np.arccos(np.clip(np.linalg.det(xy)/a**2,-1,1)),
                     np.arctan2(u[1,0],u[0,0]),np.arctan2(v[1,0],v[0,0])])

def design(m,h,p,plx):
    # Linear components in the order Ncos,Nsin,Ecos,Esin,Zcos,Zsin for B-A.
    # Star has reversed displacement and velocity sign.
    phi=2*pi*(m.t-REF)/p
    u=np.stack((cos(phi),sin(phi)),axis=1)
    d=np.zeros((m.nobs,6))
    img,hr,ast,rv,_=m.blockslices
    xy=np.zeros((m.n,2,6))
    xy[:,0,2:4]=u[:m.n];xy[:,1,:2]=u[:m.n]
    if h=='B':xy[m.c]=0.
    d[img]=(m.W@xy).reshape(-1,6)
    if h=='A':
        vel=2*pi*AU/(86400*p*plx)*u[:,::-1]*np.array([1.,-1.])
        d[hr,4:]=m.WR@vel[m.n:m.ia.start]
        if m.gaia:
            d[ast,:2]=m.alop@(-m.c0[:,None]*u[m.ia])
            d[ast,2:4]=m.alop@(-m.s[:,None]*u[m.ia])
        if m.rvs:d[rv,4:]=m.vop@vel[m.iv]
    return d

def poles(power=14):
    a,o,f=qmc.Sobol(d=3,scramble=True,seed=179).random_base2(power).T
    angles=np.array([np.ones_like(a),np.arccos(2*a-1),2*pi*o,pi*f])
    near=angles[:,:2**(power-2)].copy()
    near[1]=np.where(near[1]<pi/2,.15*near[1],pi-.15*(pi-near[1]))
    flat=np.array([np.ones(64),np.repeat([0.,pi],32),np.zeros(64),np.tile(np.arange(32)*pi/32,2)])
    angles=np.column_stack((angles,near,flat))
    return angles,basis(angles).T
ANG,DIR=poles()

def residualize(U,d):
    return d-U@(U.T@d)

def seeds(m,null,h,per=P0,num=1):
    J,r=null.jac,null.fun
    b=design(m,'B',per,null.x[15])[:,:4]
    U=np.linalg.qr(J)[0]
    B=residualize(U,b)
    proj=np.linalg.pinv(B)
    if h=='B':return [np.r_[null.x,from_sky(-proj@r)]]
    a=design(m,'A',per,null.x[15])
    if h=='AB':U=np.linalg.qr(np.column_stack([J,b]))[0]
    X=residualize(U,a)
    nume=-DIR@(X.T@r)
    denom=((DIR@(X.T@X))*DIR).sum(1)
    gain=nume**2/denom
    starts=[]
    for j in range(num):
        k=gain.argmax()
        v=ANG[:,k].copy()
        v[0]=nume[k]/denom[k]
        u=np.r_[null.x,v]
        if h=='AB':u=np.r_[u,from_sky(-proj@(r+a@basis(v)))]
        starts.append(u)
        gain[np.abs(DIR@DIR[k])>1.55]=-np.inf
    return starts

def run_case(case,kw,base=None,deep=False,both=False):
    m=Joint(**kw)
    if base is None:base=BEFORE
    fits={'':m.fit(base['none'])}
    starts=[]
    for h in (['B','A','AB'] if both else ['B','A']):
        starts=[base[h]]
        starts+=seeds(m,fits[''],h,num=4 if deep else 1)
        if deep and 'A' in h:
            trial=np.array(starts[1])
            trial[18]*=-1
            starts.append(trial)
        if h=='AB':starts.append(np.r_[fits['A'].x,fits['B'].x[17:]])
        trials=[m.fit(t,h) for t in starts]
        fits[h]=min(trials,key=lambda x:x.cost)
    rows=[m.summary(v,h,case) for h,v in fits.items()]
    for r in rows:r['gain']=rows[0]['score']-r['score']
    print(case,'A-B',round(rows[2]['score']-rows[1]['score'],3),
          [(r['host'],round(r['score'],3),round(r.get('A_mass_mj',0),3),round(r.get('B_mass_mj',0),3),r['converged']) for r in rows],flush=True)
    return rows,{h or 'none':v.x for h,v in fits.items()}

CASES={'gaia':{},'gaia_rvs':dict(rvs=True),
       'omit_jul23':dict(omit=60127.218),'omit_jun25':dict(omit=60834.317),
       'independent30':dict(al_floor=.030),'grouped50':dict(group=.050),
       'independent87':dict(al_floor=.0873),'no_colour':dict(color=False),
       'decouple_plx':dict(free_gaia_plx=True),'first6':dict(mode='first6'),'first4':dict(mode='first4'),
       'all6':dict(mode='all6'),'all4':dict(mode='all4'),'imaging50':dict(floor=.05),
       'harps_cor':dict(jitter=50.,corr=50.),'harps100':dict(jitter=100.)}

def run():
    old=Joint(gaia=False)
    rows=[]
    for h in ['','B','A','AB']:
        v=old.fit(BEFORE[h or 'none'],h)
        r=old.summary(v,h,'original')
        r['gain']=rows[0]['score']-r['score'] if rows else 0.
        rows.append(r)
    base=None
    for tag,kwargs in CASES.items():
        result,params=run_case(tag,kwargs,base,deep=tag=='gaia',both=tag in ['gaia','gaia_rvs','omit_jul23'])
        rows+=result
        if tag=='gaia':base=params
        write('fixed.csv',rows)
if __name__=='__main__':run()
