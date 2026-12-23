"""Reweight marginalized astrometry by the RV likelihood using shared orbital phase.
Independent velocity offsets, integrated jitter and K sign. See README for priors.
"""
from orbit import *
import pandas as pd
from scipy.special import ndtr
from scipy.stats import norm
FLOORS={'GaiaRVS':.30,'APOGEE':.15,'LAMOST_MRS':1.,'LAMOST_LRS':3.,'BOSS':3.,'RAVE':1.}
def rvshape(draw,t):
    P,e,M,r,k,alpha,ci,w,om=draw[:,:9].T
    E=kepler(2*np.pi*(t*365.25)[None,:]/P[:,None]+M[:,None],e[:,None])
    e=e[:,None];w=w[:,None]
    return (np.cos(w)*(1.-e*e)*np.cos(E)-np.sin(w)*np.sqrt(1-e*e)*np.sin(E))/(1-e*np.cos(E))
def amplitude(draw):
    P,e,M,r,k,alpha,ci=draw[:,:7].T
    return 2*np.pi*4.74047*365.25*(alpha/np.maximum(draw[:,13],.01))*np.sqrt((1-ci*ci)/(1-e*e))/P
def ingest(sub):
    # Separate, unconstrained instrument offsets. Singleton series cannot constrain shape.
    n=sub.groupby('instrument').source_id.transform('size')
    return sub[n>1].reset_index(drop=True)
def rvfit(sub,draw,scale=10.,grids=44):
    rv=ingest(sub)
    n=len(draw);z=np.zeros(n)
    if not len(rv):return z,z,0.,z,z
    t=(rv.tcb_jd.to_numpy()-2457936.875)/365.25
    v=rv.rv_kms.to_numpy()
    f=np.array([FLOORS[ins] for ins in rv.instrument])
    var=rv.err_kms.to_numpy()**2+f*f
    h=rvshape(draw,t)
    kd=amplitude(draw)
    # A line in velocity with separate offsets for comparison, prior sd=3 km/s/yr.
    h=np.vstack([h,3./scale*t])
    ins=[np.where(rv.instrument.to_numpy()==q)[0] for q in rv.instrument.unique()]
    jitter=.03*np.exp(np.log(200./.03)*(np.arange(grids)+.5)/grids)
    wt=1/(var+jitter[:,None]**2)
    null=.5*np.log(wt).sum(axis=1)
    g=np.zeros((len(h),grids));b=g.copy()
    for ix in ins:
        W=wt[:,ix]
        sw=W.sum(axis=1)
        y=v[ix];y=y-y.mean();ym=W@y/sw
        q=h[:,ix]
        g+=(q*q)@W.T-(q@W.T)**2/sw
        b+=q@(W*(y-ym[:,None])).T
        null-=.5*(np.log(sw)+(W*(y-ym[:,None])**2).sum(axis=1))
    null-=logsumexp(null)
    g=g.clip(min=0)
    var=1./(g+scale**-2)
    lnz=.5*(b*b*var+np.log(var/scale**2))+null
    lr=logsumexp(lnz,axis=1)
    dark=logsumexp(null-.5*kd[:,None]**2*g[:-1]+np.logaddexp(b[:-1]*kd[:,None],-b[:-1]*kd[:,None])-np.log(2.),axis=1)
    # Joint draws for the amplitude and jitter conditional on astrometry, one RV draw per orbit.
    rng=np.random.default_rng(9919)
    ind=(np.cumsum(np.exp(lnz[:-1]-lr[:-1,None]),axis=1)<rng.random((n,1))).sum(axis=1).clip(max=grids-1)
    amp=(var*b)[np.arange(n),ind]+rng.normal(size=n)*np.sqrt(var[np.arange(n),ind])
    return lr[:-1],dark,float(lr[-1]),amp,jitter[ind]
def q(x,w,probs=(.16,.5,.84)):
    ix=np.argsort(x)
    return np.interp(probs,np.cumsum(w[ix])/w.sum(),x[ix])
def wnorm(lr):return np.exp(lr-logsumexp(lr))
def le(lr):return logsumexp(lr)-np.log(len(lr))
def summarize(sid,rv,reps):
    rr=[np.load('cache/%s_%s.npz'%(sid,j)) for j in reps]
    d=np.vstack([r['draw'] for r in rr])
    span=float(rr[0]['span'])
    lr,dark,line,amp,jit=rvfit(rv,d)
    w=wnorm(lr);wd=wnorm(dark)
    z=np.array([float(r['logz']) for r in rr]); za,zj=[float(rr[0][k]) for k in ('acc','jerk')]
    P=d[:,0];ps=q(P,w);ap=np.percentile(P,[16,50,84])
    long=P>span
    short=P<.5*HI
    used=ingest(rv)
    row=dict(idx=list(DATA).index(sid)+1,source_id=sid,n_al=int(rr[0]['n']),span_d=span,n_rv=len(rv),used_rv=len(used),
        series='|'.join(str(i)+'='+str(n) for i,n in rv.instrument.value_counts().sort_index().items()),
        lnB_ast=le(z),lnB_acc=za,lnB_jerk=zj,lnB_rv=le(lr),lnB_rvline=line,
        lnB_joint=le(z)+le(lr),dlnB_arc=le(z)+le(lr)-max(za,zj)-max(0.,line),
        lnB_dark_rv=le(dark),P_dark_d=q(P,wd)[1],prob_dark_long=wd@long,
        P16_ast_d=ap[0],P50_ast_d=ap[1],P84_ast_d=ap[2],prob_ast_long=long.mean(),
        P16_d=ps[0],P50_d=ps[1],P84_d=ps[2],prob_long=w@long,
        prob_beyond_old=w@(P>OLD),prob_old5=w@(abs(P/OLD-1)<.05),
        P50_cap50yr_d=q(P,w*short)[1],prob_long_cap50yr=(w*short)@long/(w@short),
        P50_compact_d=q(P,w*(d[:,3]<3))[1],upper_tail=w@(P>.8*HI),ess_rv=1/(w@w),ess_dark=1/(wd@wd),
        ess_min=min(r['track'][-1,1] for r in rr),zrange=np.ptp(z),peak_weight=max(r['track'][-1,2] for r in rr),
        P50_run_frac=np.ptp([q(p,wnorm(wt))[1] for p,wt in zip(np.split(P,len(rr)),np.split(lr,len(rr)))])/ps[1])
    for key,i in [('e',1),('alpha_mas',5),('plx_mas',13),('kappa',4),('inc_deg',6)]:
        xx=d[:,i] if i!=6 else np.degrees(np.arccos(d[:,6]))
        for suffix,x in zip(['16','50','84'],q(xx,w)):row[key+'_'+suffix]=x
    for key,xx in [('K_kms',abs(amp)),('jitter_kms',jit)]:
        for suffix,x in zip(['16','50','84'],q(xx,w)):row[key+'_'+suffix]=x if len(used) else np.nan
    ind=resample(lr,1024,np.random.default_rng(row['idx']))
    np.savez_compressed('cache/'+sid+'_joint.npz',draw=d[ind],K=amp[ind],jitter=jit[ind])
    return row
def main():
    p=argparse.ArgumentParser();p.add_argument('--pilot',action='store_true')
    a=p.parse_args();rv=pd.read_csv('rv_epochs.csv',dtype={'source_id':str})
    out=[]
    for sid in DATA:
        if a.pilot and not Path('cache/'+sid+'_0.npz').exists():continue
        d=summarize(sid,rv[rv.source_id==sid],[0] if a.pilot else [0,1])
        out.append(d)
    df=pd.DataFrame(out)
    print(df['idx used_rv lnB_ast lnB_rv lnB_rvline dlnB_arc P50_d prob_long prob_beyond_old ess_rv zrange P50_run_frac'.split()].round(3).to_string(index=False))
    df.to_csv('pilot.csv' if a.pilot else 'fits.csv',index=False,float_format='%.9g')
if __name__=='__main__':main()
