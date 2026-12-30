"""Design of a paired differential astrometry experiment. Angular units are explicit."""
from common import *
from cd import choose
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.stats import chi2,ncx2
from scipy.optimize import brentq
ref=read(I/'hdref.csv')[0]
period=float(ref['period'])
M=float(ref['mb'])
A=float(ref['ma'])*1047.35
pi_mas=float(ref['plx'])
def sep(total,per=period):return ((total/1047.35)*(per/365.25)**2)**(1./3)
def ref_wobble(mass,per=period):return 1000.*pi_mas*sep(M,per)*mass/M
def matched(m):return brentq(lambda p:1000*pi_mas*sep(A+p)*p/(A+p)-ref_wobble(m),0.,100.)
def geometry(row):
    # EN horizontal geometry from VLTI User Manual (P118), section 5.3.
    # Exact station heights, atmospheric refraction and delay line strokes
    # require the instrument-specific observability service.
    en=np.array([[24.8,50.8],[54.8,86.5],[113.2,64.3],[30.,35.7],[88.3,13.5],[58.3,-22.2]])
    phi,dec=np.deg2rad([-24.627,-12-47/60-.07/3600])
    result=[]
    for dt in [-.5,0.,.5]:
        h=np.pi/12.*(float(row['HA_h'])+1.0027379*dt)
        u=np.array([np.cos(h),-np.sin(phi)*np.sin(h)])
        v=np.array([np.sin(dec)*np.sin(h),np.cos(dec)*np.cos(phi)+np.sin(dec)*np.sin(phi)*np.cos(h)])
        line=np.array([-np.cos(dec)*np.sin(h),np.sin(dec)*np.cos(phi)-np.cos(dec)*np.cos(h)*np.sin(phi)])
        xyz=en@np.stack([u,v,line]).T
        np.testing.assert_allclose(np.linalg.norm(xyz,axis=1),np.linalg.norm(en,axis=1))
        uv=xyz[:,:2]
        lengths=np.linalg.norm(uv,axis=1)
        cond=np.linalg.cond(uv)
        rec=dict(dt_h=dt,shortest=fmt(min(lengths),1),longest=fmt(max(lengths),1),condition=fmt(cond,3),
                 max_LOS_projection_m=fmt(np.max(np.abs(xyz[:,2])),1))
        for label,(e,n,_)in zip(('12','13','14','23','24','34'),xyz):
            rec['u'+label]=fmt(e);rec['v'+label]=fmt(n)
        result.append(rec)
    return result
ephem=read(I/'hdeph.csv')
jobs=sorted({int(r['job'])for r in ephem if r['model']in ['0','A']})
assert len(jobs)==9 and jobs[0]==0
def get_pred(t,job,season):
    q=[r for r in ephem if int(r['job'])==job and r['season']==str(season)]
    xs=np.array([float(v['time'])for v in q])
    ys=np.array([[float(v[k])for k in ['rel_e','rel_n','c_e','c_n']]for v in q])
    inter=CubicSpline(xs,ys,axis=0,extrapolate=False)
    result=inter(t)
    assert np.isfinite(result).all()
    return result,inter(t,1)
def planrows():
    ws=[r for r in read(O/'windows.csv')if r['target']=='HD'and abs(float(r['HA_h']))<=2.45]
    # Compare equal analysis assumptions for a single fast-track block
    # and for a monitoring programme with two seasons.
    for name,design in [('short',[(2027,['05-12','06-17','07-24','08-24'])]),
                        ('paired',[(y,['05-12','06-15','07-19','08-22','09-28','11-07'])for y in (2028,2029)])]:
        slots=[]
        for year,days in design:
            slots.extend(choose(ws,[(str(year)+'-'+day,9)for day in days]))
        for ii,(row,valid)in enumerate(slots):
            row['visit']=ii+1
            season=int(row['mid_utc'][:4])-2026
            t=float(row['bjd_tdb'])-2400000.5
            y,dr=get_pred(t,0,season)
            z=np.vstack([get_pred(t,j,season)[0]for j in jobs])
            margin=np.max(np.linalg.norm((z-y).reshape(-1,2,2),axis=2),axis=0)
            rec=dict(plan=name,**row)
            for i,k in enumerate(['B','c']):
                e,n=y[2*i:2*i+2]
                de,dn=dr[2*i:2*i+2]
                rho=np.hypot(e,n)
                aim=max(rho,80.)if k=='c' else rho
                for lab,a in [('east',e),('north',n),('sep',rho),('PA',np.rad2deg(np.arctan2(e,n))%360),
                              ('fibre_e',aim*e/rho),('fibre_n',aim*n/rho),
                              ('max_model_change',margin[i]),('motion_20min_uas',1000.*np.hypot(de,dn)/72.)]:
                    rec[k+'_'+lab]=fmt(a,2)
            rec['valid_mid_dates']=' '.join(v['mid_utc'][:10]for v in valid)
            yield rec
def mq(t,model):
    u=(t-np.mean(t))/365.25
    z=[u**a for a in range({'line':2,'quad':3,'cubic':4,'season':3,'planet':3}[model])]
    if model=='season':
        season=np.cumsum(np.r_[0,np.diff(t)>155])
        for s in np.unique(season)[1:]:z.append((season==s).astype(float))
    if model=='planet':z.extend([np.cos(u*2*np.pi/6.3),np.sin(u*2*np.pi/6.3)])
    return np.stack(z,axis=1)
def projector(t,model='quad',per=period):
    # Independent wide-orbit residual modes in each tangent-plane axis.
    x=mq(t,model)
    q=np.linalg.qr(x)[0]
    R=np.eye(len(t))-q@q.T
    a=(t-t[0])*2*np.pi/per
    sv=np.column_stack([np.cos(a),np.sin(a)])
    u,s,v=np.linalg.svd(R@sv,full_matrices=False)
    U=u[:,s>1.e-8]
    return sv,R,U,s
def nodes():
    u,v=np.polynomial.legendre.leggauss(20)
    return [(0.,1.,'edge'),(1.,1.,'face')]+[(a,b,'isotropic') for a,b in zip((u+1)/2,v/2)]
def scale(t,model='quad',orientation='isotropic'):
    sv,R,U,s=projector(t,model)
    q=U.T@sv
    # Orthogonal rotations on the sky preserve the two-axis statistic.
    theta=2*np.pi*np.arange(64)/64.
    e1=q@np.array([np.cos(theta),-np.sin(theta)])
    e2=q@np.array([np.sin(theta),np.cos(theta)])
    a,b=(p*p for p in (e1,e2))
    signal=[];weight=[]
    for v,w,tag in nodes():
        if tag!=orientation:continue
        signal.extend(np.sum(a+v*v*b,axis=0));weight.extend([w/len(theta)]*len(theta))
    assert np.isclose(sum(weight),1)
    return 2*U.shape[1],np.array(signal),np.array(weight)
def times(rr):return np.array([float(r['bjd_tdb'])-2400000.5 for r in rr])
def study(schedule):
    rows=[]
    conditions=[('BA',40,0),('BA',60,0),('BA',80,0),('BA',100,0),('BA',150,0),
                ('Bc',40,60),('Bc',60,100),('Bc',60,120),('Bc',100,150),('Bc',60,180),('Bc',100,225)]
    for name in ('short','single','paired','miss_edges','combined'):
        rr=[r for r in schedule if r['plan']==('short'if name=='short'else'paired')]
        if name=='combined':rr=list(schedule)
        if name=='single':rr=rr[:6]
        if name=='miss_edges':rr=rr[1:-1]
        t=times(rr)
        for model in (['line','quad']if name=='short'else ['quad','cubic','planet','season'] if name in ('paired','combined') else ['quad']):
            for orient in ['edge','isotropic','face']:
                dof,signal,wt=scale(t,model,orient)
                threshold=chi2.isf(.01,dof)
                def probability(amplitude_over_noise):
                    return ncx2.sf(threshold,dof,signal*amplitude_over_noise**2)@wt
                r80=brentq(lambda x:probability(x)-.8,0.,1e5)
                ratio=ref_wobble(.4)/r80
                for ch,b,c in conditions:
                    sigma=np.hypot(b,c)
                    out=dict(sampling=name,n=len(rr),trend=model,dof=dof,orbit=orient,series=ch,
                        sigma_B=b,sigma_c=c,sigma_combined=fmt(sigma,1),sigma80=fmt(ratio,1),
                        m80_Mj=fmt(r80*sigma/ref_wobble(1.),3))
                    for mass in [.2,.4,.5,.8,1.]:
                        out['p%02d'%round(mass*10)]=fmt(probability(ref_wobble(mass)/sigma),5)
                    rows.append(out)
    return rows
def controls(schedule):
    rr=[r for r in schedule if r['plan']=='paired']
    t=times(rr)
    allpred=np.stack([np.array([get_pred(x,j,int(row['mid_utc'][:4])-2026)[0]for x,row in zip(t,rr)])for j in jobs])
    rows=[]
    for model in ['quad','cubic','planet','season']:
        sv,R,U,s=projector(t,model)
        for j,p in zip(jobs,allpred):
            residual=(p-allpred[0])*1000.
            for tag,v in [('BA',residual[:,:2]),('Bc',residual[:,:2]-residual[:,2:])]:
                part=R@v
                Q=U@(U.T@v)
                a=np.linalg.lstsq(R@sv,part,rcond=None)[0]
                rows.append(dict(job=j,series=tag,trend=model,axis_rms_uas=fmt(np.sqrt(np.mean(part**2))),
                     periodic_rms_uas=fmt(np.sqrt(np.mean(Q**2))),fitted_axis_uas=fmt(np.linalg.svd(a,compute_uv=False)[0])))
    return rows
if __name__=='__main__':
    schedule=list(planrows())
    save(O/'hd_visits.csv',schedule)
    save(O/'hd_uv.csv',[dict(plan=r['plan'],visit=r['visit'],**q)for r in schedule for q in geometry(r)])
    save(O/'hd_control.csv',controls(schedule))
    power=study(schedule)
    save(O/'hd_power.csv',power)
    summary=[dict(bright_mass_Mj=M-m,secondary_Mj=m,period_d=period,sep_au=fmt(sep(M),5),sep_mas=fmt(sep(M)*pi_mas,4),
                  dark_wobble_uas=fmt(ref_wobble(m),2),matched_planet_Mj=fmt(matched(m),3))for m in [.2,.4,.5,.8,1.]]
    save(O/'hd_scale.csv',summary)
    print(summary[1])
    for p in power:
        if p['orbit']=='isotropic' and p['sigma_B']==60 and p['sigma_c']in(0,100):
            print(p['sampling'],p['trend'],p['series'],p['p04'],p['p05'],p['sigma80'])
