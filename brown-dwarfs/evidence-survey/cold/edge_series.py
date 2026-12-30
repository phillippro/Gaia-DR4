"""Propagate an off-axis signal through the full-sector TESS reduction.

Both data and nuisance channels respond to a contaminating source.
Retrain the robust time detrending, clipping and local variance each
time. A sign-preserving small difference is also evaluated with fixed
weights to diagnose information changes. No optimization of period.
"""
from reopen_search import blocks,build,process,response,rd,U,save,np,os,sys
from selected_channels import exact_mask
from forced_times import info
import copy
ROOT=U/'edge'
SECT=(15,22,48,49,75,76)
def inputs(s):
    b=blocks(s,'B','every','main')
    with np.load(U/'reopen'/f'use_{s}.npz')as d:
        t=d['t'];dt=float(d['dt']);x=d['X'][:,:11];y=d['Y'][:,:5]
    with np.load(ROOT/f'edge_{s}.npz')as d:
        m=d['ystar'];v=d['before'];new=d['after']
        dm=d['ds']/86400.;err=d['noise']
    first=np.r_[0,b.n.cumsum()[:-1]]
    def avg(yy):return (np.add.reduceat(yy,first,axis=0).T/b.n).T
    assert sum(b.n)==len(y)and max(abs(avg(t)-b.t))<1.e-6
    assert np.max(abs(avg(y)[:,1]-b.y))<1.e-3
    fields=[0,1,5,6,7,2,3,4,8,9,10]
    assert np.max(abs(avg(x[:,fields])-b.p))<1.e-4
    flux=float(rd(ROOT/f'coeff_{s}.csv')[0]['flux'])
    def case(mode,injected,free,variant,clock,channel):
        p,e,d,r=clock
        z=t+dm if mode=='M'else t
        h=response(z-e-np.rint((z-e)/p)*p,np.full(len(z),dt),d,r)
        q=h*injected
        j=dict(B=1,N=4,M=16)[channel];i=dict(B=0,N=1,M=2)[channel]
        out=copy.copy(b);out.site=channel
        if free:
            out.sig=np.sqrt(avg(err[:,i].astype(float)**2)/b.n)
        else:assert channel=='B'
        if mode=='M':
            transfer=new[:,variant] if free else v[:,variant]
        else:
            transfer=np.eye(17)[1]
        if j==16:
            signal=m
        else:
            signal=y[:,j]-(m*v[j,0] if free else 0.)
        out.y=avg(signal-q*transfer[j])
        u=x.astype(float)-(m[:,None]*v[None,5:,0]if free else 0.)
        out.p=avg((u-q[:,None]*transfer[None,5:16])[:,fields])
        if not free and injected==0.:out.y=b.y;out.p=b.p
        out.ref=flux if j==16 else (24. if j==1 else 1.)
        return process(out,'main',True)
    return case,flux
def datum(h,y,w):
    u=h-(w@h/w.sum())
    d=(w*u)@u
    if d<1.e-7:return np.nan,np.nan
    return -(w*u)@y/d,d**(-.5)
def run(tag,task):
    key=('p9','p14')[task%2]
    code=task//2
    mode,free,idx,channel=[('M',False,0,'B'),('M',True,0,'B'),('M',True,0,'N'),('M',True,0,'M'),('B',True,0,'B'),('B',False,0,'B')][code]
    variants=range(12)if mode=='M'and channel=='B'else [idx]
    point=info(key)+(0.,)
    p,e,d,r=point
    source=rd(U/'reBlind/peaks_w33_every_B_main_all_1.csv')[0]
    out=[];detail=[]
    model=[inputs(s)for s in SECT]
    g=build('B','every','main','all')
    search=exact_mask(g.t,source) if key=='p9' else (abs(g.t-e-np.rint((g.t-e)/p)*p)<d/2.)
    actual=response(g.t-e-np.rint((g.t-e)/p)*p,g.dt,d,r)
    masks=dict(exact=actual,search=search)
    for j in variants:
        vals=[0.,.085,.20,1.]if mode=='M'else [0.,.042,.1]
        for loss in vals:
            h=[make(mode,loss*(flux if mode=='M'else 24.),free,j,point,channel)for make,flux in model]
            t=np.concatenate([a.t for a in h]);y=np.concatenate([a.y for a in h]);w=np.concatenate([a.w for a in h])
            assert np.array_equal(t,g.t)and min(w)>0.
            if loss==0.:
                baseline=y;ref=w
                if not free:
                    assert np.max(abs(w*g.sd**2-g.w))<1.e-6
                    assert np.max(abs(y-g.y))<1.e-6
            for kind,z in masks.items():
                beta,err=datum(z,y,w);base,unc=datum(z,baseline,ref)
                fixed=datum(z,y-baseline,ref)[0]
                label=dict(key=key,mode=mode,clock=kind,fit=int(free),site=channel,prf=j,fraction=loss,
                       n=len(z),inside=sum(z>0.),start=base,error=unc,loss=beta,se=err,delta=beta-base,fixed=fixed)
                if key=='p9'and not free and kind=='search':
                    assert abs(base-float(source['depth']))<1.e-6
                out.append(label)
                for i,s in enumerate(SECT):
                    sel=g.gid==i
                    a,b=datum(z[sel],y[sel],w[sel])
                    c,d0=datum(z[sel],baseline[sel],ref[sel])
                    detail.append(dict(**label,sector=s,events=sum(z[sel]>0.),depth_s=a,err_s=b,old_s=c,diff_s=a-c))
                if j==0 and kind=='exact':print(key,mode,free,channel,loss,round(beta,5),round(err,4),round(beta-base,6),flush=True)
    dest=ROOT/tag;dest.mkdir(exist_ok=True)
    save(dest/f'test_{task}.csv',out)
    save(dest/f'sectors_{task}.csv',detail)
if __name__=='__main__':run(sys.argv[1],int(os.getenv('SLURM_ARRAY_TASK_ID',0)))
