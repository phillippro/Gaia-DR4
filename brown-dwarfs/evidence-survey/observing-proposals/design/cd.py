"""Prospective test of the specified one-orbit solution on new data only."""
from common import *
import numpy as np
from scipy.stats import norm
t0,P,K,M0,e,w=map(float,(only(read(I/'clock.csv'),n=1)[s]for s in ['start','P','K','M0','e','w']))
obs=read(I/'published.csv')
td=np.array([float(r['time'])for r in obs])+t0
a0=np.mean(td)
def g(t,per=P,offset=0.,ec=e,arg=w):
    m=((t-a0)*2*np.pi/per+(a0-t0)*2*np.pi/P+M0+offset+np.pi)%(2*np.pi)-np.pi
    an=m
    for j in range(8):
        an=an-(an-ec*np.sin(an)-m)/(1-ec*np.cos(an))
    f=2.*np.arctan2(np.sqrt(1+ec)*np.sin(an/2),np.sqrt(1-ec)*np.cos(an/2))
    return np.cos(f+arg)+ec*np.cos(arg)
def validate():
    y,r=np.array([[float(v[k])for v in obs]for k in ['velocity','residual']])
    assert np.max(np.abs(y-r-K*g(td)-float(only(read(I/'clock.csv'),n=1)['intercept'])))<1.e-6
def project(t,y,terms='constant',berv=None):
    x=[np.ones_like(t)]
    if 'trend'in terms:x.append((t-t.mean())/365.25)
    if 'BERV'in terms:x.append(berv-berv.mean())
    v=np.array(x).T
    return y-v@np.linalg.lstsq(v,y,rcond=None)[0]
def offsets(ts):
    data=read(I/'cdsky.csv')
    dates0=[date.fromisoformat(r['date']).toordinal()for r in data]
    a,b=np.array([[float(v[k])for v in data]for k in ['E50','N50']])
    # Short linear extrapolation from two wide-orbit medians is an acquisition
    # guide only. Epoch to epoch curvature is intentionally not modeled here.
    x=(np.array([date.fromisoformat(d).toordinal()for d in ts])-dates0[0])/(dates0[1]-dates0[0])
    return (a[0]+x*np.diff(a)[0],b[0]+x*np.diff(b)[0])
def choose(windows,plan):
    rows=[]
    for j,(requested,width) in enumerate(plan):
        def delta(r):return abs((date.fromisoformat(r['mid_utc'][:10])-date.fromisoformat(requested)).days)
        valid=sorted([r for r in windows if delta(r)<=width],key=lambda r:r['mid_utc'])
        assert valid
        mid=min(valid,key=delta)
        row=dict(visit=j+1,window_start=valid[0]['mid_utc'][:10],window_end=valid[-1]['mid_utc'][:10],n_screened=len(valid),**mid)
        rows.append((row,valid))
    return rows
def info(row):
    t=float(row['bjd_tdb'])
    de,dn=offsets([row['mid_utc'][:10]])
    pa=np.rad2deg(np.arctan2(de[0],dn[0]))%360
    return dict(order='HK' if row['visit']%2 else 'KH',
                phase_M=fmt((((t-t0)/P)+M0/(2*np.pi))%1,4),g=fmt(g(t),6),nominal_ms=fmt(K*g(t),1),
                east_mas=fmt(de[0],0),north_mas=fmt(dn[0],0),rho_mas=fmt(np.hypot(de[0],dn[0]),0),
                PA_deg=fmt(pa,1),slit_PA_deg=fmt((pa+90)%180,1))
def plans(ws):
    for season,pts in [
            ('early',[('2027-09-05',3),('2027-09-14',4),('2027-09-27',5),('2027-10-18',5),
                      ('2027-11-03',6),('2027-11-22',7),('2027-12-12',5),('2027-12-27',4)]),
            ('late',[('2028-01-05',4),('2028-01-20',6),('2028-02-06',6),('2028-02-20',5),
                     ('2028-03-06',5),('2028-03-19',5),('2028-04-01',5),('2028-04-12',4)]),
            ('full',[('2028-09-09',6),('2028-10-04',8),('2028-11-08',8),('2028-12-13',8),
                     ('2029-01-05',7),('2029-02-03',7),('2029-03-12',8),('2029-04-09',6)])]:
        ob=choose(ws,pts)
        yield season,ob
def tests(slots,name):
    rr=[x[0]for x in slots]
    t=np.array([float(r['bjd_tdb']) for r in rr])
    b=np.array([float(r['BERV_kms']) for r in rr])
    y=g(t)
    print(name,'t',','.join(r['mid_utc'][5:10] for r in rr))
    print('velocity',np.round(y*K).astype(int),'berv',b)
    out=[]
    for cut in ['constant','trend','BERV','trend+BERV','drop1','drop2']:
        sel=np.arange(len(t))>=({'drop1':1,'drop2':2}.get(cut,0))
        x=project(t[sel],y[sel],cut,b[sel])
        # With one constant, K-hat is contrast dot y / (contrast dot contrast).
        h=np.linalg.norm(x)
        for sig0 in [75,100,125,150,200,250]:
            for amp in [0.,120.,222.,K]:
                row=dict(plan=name,model=cut,n=sum(sel),sigma_ms=sig0,K_ms=fmt(amp),lever=fmt(h,4),
                          se_K=fmt(sig0/h),power_1pct=fmt(norm.cdf(amp*h/sig0-norm.ppf(.99)),5))
                out.append(row)
        if cut in ['constant','trend','BERV']:
            print(cut,fmt(h),[r['power_1pct']for r in out if r['model']==cut and r['sigma_ms']==100])
    return out
if __name__=='__main__':
    validate()
    ws=[r for r in read(O/'windows.csv')if r['target']=='CD']
    rows=[];power=[]
    for name,slots in plans(ws):
        rows.extend(dict(plan=name,**r,**info(r))for r,_ in slots)
        power+=tests(slots,name)
    save(O/'cd_visits.csv',rows)
    save(O/'cd_power.csv',power)
