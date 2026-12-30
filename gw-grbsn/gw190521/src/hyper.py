"""Integrate the uncertainty in the archived continuum fit for the main smooth hypotheses.

Conditional on the hyperparameters, the archive and event are treated as separate
realizations with separate intercepts. Archive-only (cut) and training-updated
(normalizer ratio) results are both recorded. Neither is a merger Bayes factor.
"""
import time,argparse
from continuum import Archive,KEYS,BOUNDS,unpack,pack,qmc
from prediction import *
from brightness import contrast
from scipy.stats import chi2
NAMES=('unrelated','pspl','decay')
def proposal(arc,center,cov,power,seed,df=7.):
    # Student proposal concentrated on the archival MAP, with all five
    # hyperparameters free. Normalizing constants drop out of each ratio.
    u=qmc.Sobol(6,scramble=True,seed=int(seed)).random_base2(power)
    z=ndtri(np.clip(u[:,:5],1.e-14,1.-1.e-14))
    z*=np.sqrt(df/chi2.ppf(u[:,5],df))[:,None]
    pts=center+z@np.linalg.cholesky(cov).T
    lw=.5*(df+5)*np.log1p((z*z).sum(axis=1)/df)
    lo,hi=np.array(BOUNDS).T
    ok=np.all((pts>=lo)&(pts<=hi),axis=1)
    ref=arc.objective(center,False)
    for i in np.where(ok)[0]:
        yield i,pts[i],lw[i]+ref-arc.objective(pts[i],False)
def bank(nd,power,seed):
    bank={}
    for j,name in enumerate(NAMES):
        v,imp=proposal_draw(get_proposal(name),power,seed+48333*j)
        h=[];cap=[]
        for k in range(0,len(v),512):
            val,d=shape(nd,name,ndtr(v[k:k+512]))
            h.append(val);cap.append(d['cap'])
        bank[name]=(np.ascontiguousarray(np.vstack(h)),np.concatenate(cap),imp)
    return bank
def evaluate(ev,bank):
    record={}
    C=cho_factor(ev.C[:-1,:-1])
    logref=-.5*ev.y[:-1]@ev.z-np.log(np.diag(C[0])).sum()
    log0=-.5*ev.Y**2-np.log(np.sqrt(2*np.pi)*ev.sd*U)
    record.update(zero_lnp=log0,zero_logz=logref)
    for name,(h,cap,imp) in bank.items():
        x=h[:,:-1]
        q=np.einsum('ij,ij->i',x@ev.prec,x)
        z=x@ev.z
        k=h@ev.innov
        scale=np.inf if name=='pspl' else .5
        tr=integrate(q,z,cap,scale)[0]+imp
        jt=integrate(q+k*k,z+k*ev.Y,cap,scale)[0]+imp
        record.update({name+'_logp':log0+logsumexp(jt)-logsumexp(tr),
                       name+'_logz':logref+logsumexp(tr)-np.log(len(tr)),
                       name+'_shape_ess':ess(softmax(tr)),name+'_shape_ess_j':ess(softmax(jt))})
    return record
def summary(records):
    f=lambda k:np.array([r[k] for r in records],float)
    lw=f('archive_lw');labels=f('block')
    result=[]
    for g in sorted(set(labels)) + [None]:
        ix=(labels==g) if g is not None else np.ones(len(lw),bool)
        logm=lw[ix]-logsumexp(lw[ix])
        w=np.exp(logm)
        out=dict(block='all' if g is None else int(g),n_valid=len(w),archive_ESS=ess(w),max_archive_weight=w.max())
        for name in NAMES:
            ll=f(name+'_logz')[ix];lp=f(name+'_logp')[ix]
            out[name+'_cut']=logsumexp(logm+lp)
            out[name+'_updated']=logsumexp(logm+ll+lp)-logsumexp(logm+ll)
            out[name+'_training_ESS']=ess(softmax(logm+ll))
            out[name+'_joint_ESS']=ess(softmax(logm+ll+lp))
            out[name+'_archive_weighted_shape_ESS']=w@f(name+'_shape_ess')[ix]
        for label in ['cut','updated']:
            for name in NAMES[1:]:
                out['d_'+name+'_'+label]=out['unrelated_'+label]-out[name+'_'+label]
        for key in KEYS+['sigma_contrast','d_pspl','d_decay']:
            for q,v in zip([5,50,95],quant(f(key)[ix],w,[.05,.5,.95])):
                out[key+'_'+str(q)]=v
        result.append(out)
    return result
def run(nblocks=4,gpower=6,spower=11):
    arc=Archive()
    center=pack(SET['kernels']['archive'])
    cov=np.linalg.inv(arc.hessian(center))
    assert np.linalg.eigvalsh(cov).min()>0.
    ev=Event();nd=Nodes(ev)
    _,w=contrast(ev,'r')
    start=time.perf_counter()
    records=[]
    rep=[]
    for block in range(nblocks):
        curves=bank(nd,spower,90584+block*797767)
        ref=evaluate(ev,curves)
        print('reference',block,ref['pspl_logp'],ref['unrelated_logp'],ref['decay_logp'],flush=True)
        rep.append(dict(block=block,**ref))
        write('hyper_pilot.csv',rep)
        for j,x,lw in proposal(arc,center,cov,gpower,214324+block*39617):
            p=unpack(x)
            e=Event(covariance=p)
            rec=evaluate(e,curves)
            rec.update(block=block,index=j,archive_lw=lw,sigma_contrast=U*np.sqrt(w@e.C@w),
                    d_pspl=rec['unrelated_logp']-rec['pspl_logp'],d_decay=rec['unrelated_logp']-rec['decay_logp'],**p)
            records.append(rec)
            if len(records)%16==0:
                print('done',len(records),'seconds',round(time.perf_counter()-start,1),flush=True)
                write('hyper_draws.csv',records)
        write('hyper_draws.csv',records)
        summ=summary(records)
        write('hyper_scores.csv',summ)
        print('pooled',*(round(summ[-1][k],4) for k in ['archive_ESS','d_pspl_cut','d_pspl_updated','d_decay_updated']),flush=True)
if __name__=='__main__':
    run()
