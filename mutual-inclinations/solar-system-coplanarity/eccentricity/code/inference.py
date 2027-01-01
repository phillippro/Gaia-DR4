"""Fit one trend and its constant analogue per sample and model."""
from dataclasses import dataclass
from pathlib import Path
import argparse,os,time,zlib
import numpy as np
import pandas as pd
from scipy.special import erf,softmax,roots_legendre
from orbits import CAP,JS,SOLAR,WIDTHS,SHAPE,TMP,scale,prob_quant
from population_fit import MODELS,Spec
from quadrature import fit,compare,se

@dataclass(frozen=True)
class Case:
    sample:str='primary82'
    predictor:str='maximum'
    prior:str='shared'
    sd:float=1.
    matched:bool=False
    trigger:float=0.
    replica:object=None
    shape:tuple=SHAPE
    def spec(self,law):
        return Spec(law,True,self.predictor,self.prior,self.sd,self.trigger,self.matched)

# Only models fully specified by the published maximum-eccentricity grids.
# Keep the original case names for deterministic scrambling seeds.
CASES={
    'checked': Case('checked82'),
    'checked_mass': Case('checked70'),
    'checked_catalogue': Case('checked62'),
    'checked_same': Case('checkedSame62'),
    'checked_forecast': Case('checked15'),
    'checked_published': Case('checked46'),
    'checked_parent': Case('checked68'),
    'checked_prior_half': Case('checked82', sd=.5),
    'checked_prior_double': Case('checked82', sd=2.),
    'checked_matched': Case('checked82', matched=True),
    'checked_matched_catalogue': Case('checked62', matched=True),
    'checked_matched_mass': Case('checked70', matched=True),
}
LARGE={'checked','checked_mass','checked_catalogue','checked_published','checked_matched',
       'checked_matched_catalogue','checked_matched_mass'}

CURVE_CASES = LARGE - {"checked_matched_mass"}

def specs(name):
    if name=='checked':return (15,8,14)
    if name in LARGE:return (14,6,13)
    return (13,4,12)

def load_bank(c):
    # The release starts after the per-star interpolation step. Every
    # supported case uses exactly the same basis and orientation average.
    from grids import load
    if (c.predictor,c.prior,c.trigger,c.replica,c.shape)!=('maximum','shared',0.,None,SHAPE):
        raise ValueError('These grids support only the published basis')
    return load(c.sample)

def solve(name,law,bank=None,quick=False,verbose=False,settings=None,cache=True):
    c=CASES[name]
    t=c.spec(law)
    if bank is None:bank=load_bank(c)
    m,r,pilot=settings or ((9,3,9) if quick else specs(name))
    key=zlib.crc32(('observed-e-01/'+name+'/'+MODELS[law]).encode())
    def compute(spec,seed):
        return fit(bank,spec,name,seed,m=m,reps=r,pilot=pilot,cache=cache,
                   extra=str(c.replica),verbose=verbose)
    full=compute(t,key)
    null=compute(t.base(),key+435177)
    return full,null

def integrated_e(params,limit,upper=False,order=24):
    """Average over x=max(e1,e2) in a requested interval, using its exact CDF."""
    assert params.model.predictor=='maximum' and not params.model.trigger
    lo,hi=(limit,CAP) if upper else (0.,limit)
    r,w=roots_legendre(order)
    x=.5*(hi-lo)*r+.5*(hi+lo);weights=.5*(hi-lo)*w
    name=params.model.prior
    if name in ('uniform','beta13'):
        if name=='uniform':
            p=x/CAP;dp=np.full_like(x,1./CAP)
        else:
            p=1.-(1.-x/CAP)**3;dp=3*(1-x/CAP)**2/CAP
        prob=np.broadcast_to(2.*p*dp,(len(params),len(x)))
    else:
        s=np.array({'alternative':(.05,.175),'broad':(.12,.35)}.get(name,WIDTHS))
        norm=erf(CAP/(np.sqrt(2.)*s))
        a=erf(x[None,:]/(np.sqrt(2.)*s[:,None]))/norm[:,None]
        b=np.sqrt(2./np.pi)*np.exp(-.5*(x[None,:]/s[:,None])**2)/(s*norm)[:,None]
        a=np.vstack([a,x/CAP]);b=np.vstack([b,np.full_like(x,1./CAP)])
        if name=='independent':prob=2.*(params.w@a)*(params.w@b)
        else:prob=params.w@(2.*a*b)
    v=prob*weights
    return np.column_stack([v.sum(1)]+[(params.cdf(x,t)*v).sum(1) for t in (JS,10.,15.)])

def joint_predictions(fit):
    p=fit.params
    out=[]
    for start in range(0,len(p),4096):
        q=p.sub(slice(start,start+4096))
        out.append(np.hstack([integrated_e(q,limit,high) for limit,high in
                             [(float(SOLAR.max()),False),(.1,False),(.4,True)]]))
    a,b,c=np.split(np.vstack(out),3,axis=1)
    return dict(P_e_JS=a[:,0],P_joint_JS=a[:,1],F_JS_given_lowest=a[:,1]/a[:,0],
        P_e_10=b[:,0],P_joint_10_JS=b[:,1],F_JS_given_low=b[:,1]/b[:,0],
        F15_given_low=b[:,3]/b[:,0],P_e_high=c[:,0],P_high_align10=c[:,2],
        F10_given_high=c[:,2]/c[:,0],F15_given_high=c[:,3]/c[:,0],
        delta_group_F15=c[:,3]/c[:,0]-b[:,3]/b[:,0])

def metrics(p):
    a,b,c=p.cdf([.1,.4,p.model.solar],15.).T
    x,y,z=p.cdf([.1,.4,p.model.solar],JS).T
    d,e=p.cdf([.1,.4],10.).T
    out=dict(slope=p.b,F15_low=a,F15_high=b,F15_solar=c,delta15=b-a,
             F10_low=d,F10_high=e,delta10=e-d,
             Fjs_low=x,Fjs_high=y,Fjs_solar=z,deltaJS=y-x)
    if p.model.law:
        out['scale_cold'],out['scale_hot']=scale(p.s).T
        out['broad_weight']=p.latent(.25)[:,0]
    else:out['scale_ref']=scale(p.latent(.25))[:,0]
    if p.model.prior not in ('uniform','beta13'):
        for j,name in enumerate(['e_cold','e_warm','e_uniform']):out[name]=p.w[:,j]
    return out

def summarize(fit,extended=False):
    p=fit.params
    vals=metrics(p)
    if extended:vals.update(joint_predictions(fit))
    v=fit.weights
    n=len(fit.eps)
    W=np.stack([softmax(e['lw']) for e in fit.eps])
    result=dict(case=fit.name,model=MODELS[p.model.law],trend=p.model.slope,n=len(fit.rows))
    index=dict(result)
    records=[]
    for name,x in vals.items():
        low,med,high=prob_quant(x,v)
        avg=v@x
        rw=x.reshape(n,-1)
        means=(rw*W).sum(axis=1)
        records.append(dict(**index,metric=name,mean=avg,lo=low,median=med,hi=high,mean_mcse=se(means)))
        if name in ('slope','delta15','Fjs_solar','F15_low','F15_high','P_joint_JS','P_e_JS','delta10'):
            result.update({name+'_lo':low,name:med,name+'_hi':high})
    for tag,flag in [('p_increase',p.b>0),('p_rare',vals['Fjs_solar']<.05),
                     ('p_loss10',vals['delta15']<-.10),('p_gain10',vals['delta15']>.10)]:
        result[tag]=v@flag
        result[tag+'_mcse']=se((W*flag.reshape(n,-1)).sum(1))
    result['mean_change']=v@vals['delta15']
    return result,records

def curve(fit,steps=48):
    p=fit.params;v=fit.weights
    out=[]
    for x in np.unique(np.r_[np.linspace(0.,CAP,steps),p.model.solar,.10,.40]):
        obj=dict(case=fit.name,model=MODELS[p.model.law],trend=p.model.slope,predictor=float(x))
        for t,tag in [(15.,'F15'),(JS,'Fjs')]:
            y=p.cdf(x,t)[:,0]
            med=prob_quant(y,v,(.025,.16,.50,.84,.975))
            obj.update({tag+'_'+label:value for label,value in zip(['low','lo68','median','hi68','high'],med)})
            obj[tag+'_mean']=v@y
        out.append(obj)
    return out

def record(full,null,extended=False):
    summary,metrics_a=summarize(full,extended)
    control,metrics_b=summarize(null,extended)
    a=full.actual_loo
    names=list(full.rows.host)
    scores=full.pointwise-null.pointwise
    summary.update(**compare(full,null),null_p_rare=control['p_rare'],
                   null_p_rare_mcse=control['p_rare_mcse'],null_Fjs=control['Fjs_solar'],
                   loo_p_min=a[:,0].min(),loo_p_max=a[:,0].max(),
                   omit_min=names[np.argmin(a[:,0])],omit_max=names[np.argmax(a[:,0])])
    omitted=[dict(case=full.name,model=MODELS[full.spec.law],host=h,
           p_increase=a[j,0],p_rare=a[j,1],mean_change=a[j,2],mean_slope=a[j,3],
           score_trend=full.pointwise[j],score_constant=null.pointwise[j],
           difference=scores[j]) for j,h in enumerate(names)]
    return summary,metrics_a+metrics_b,omitted,[full.diagnostics(),null.diagnostics()]

def location(name,quick=False):
    return (TMP/'quick' if quick else TMP/'replay')/name

FILES=['results','intervals','deletions','integration']
def write(d,path):
    path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_suffix('.'+str(os.getpid())+'.part')
    pd.DataFrame(d).to_csv(tmp,index=False)
    tmp.replace(path)

def run(name,quick=False,only=None,verbose=False):
    c=CASES[name]
    start=time.monotonic()
    bank=load_bank(c)
    print('Fit',name,len(bank.rows),round(time.monotonic()-start,1),flush=True)
    dist=[];records=[[],[],[],[]]
    for law in ([only] if only is not None else [1,0]):
        full,null=solve(name,law,bank,quick,verbose)
        more=c.predictor=='maximum' and not c.trigger and c.replica is None
        main,metrics,deleted,diag=record(full,null,more)
        records[0].append(main)
        for i,data in enumerate((metrics,deleted,diag)):records[i+1].extend(data)
        if name in CURVE_CASES:
            dist.extend(curve(full))
        print(name,MODELS[law],'change / interval / sign / elpd / rare',
              *[round(main[k],5) for k in ('delta15','delta15_lo','delta15_hi','p_increase','delta_elpd','elpd_se','p_rare')],
              'seconds',round(time.monotonic()-start,1),flush=True)
    folder=location(name,quick)
    if only is not None:folder=folder/(str(only)+'_partial')
    for file,data in zip(FILES,records):write(data,folder/(file+'.csv'))
    if dist:write(dist,folder/'curves.csv')

def collect(names,quick=False):
    for tag in [*FILES,'curves']:
        records=[]
        for key in names:
            p=location(key,quick)/(tag+'.csv')
            if tag=='curves' and not p.exists():continue
            a=pd.read_csv(p)
            assert set(a['case'])=={key} and set(a.model)==set(MODELS)
            records.append(a)
        if records:write(pd.concat(records,ignore_index=True), (TMP/'quick' if quick else TMP/'replay')/(tag+'.csv'))

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('names',nargs='*')
    ap.add_argument('--only',type=int,choices=[0,1])
    ap.add_argument('--verbose',action='store_true')
    ap.add_argument('--quick',action='store_true')
    ap.add_argument('--collect',action='store_true')
    a=ap.parse_args()
    names=a.names or ['checked']
    if set(names)-set(CASES):
        ap.error('Supported cases: '+', '.join(CASES))
    if a.collect:return collect(names,a.quick)
    for name in names:run(name,a.quick,a.only,a.verbose)

if __name__=='__main__':main()
