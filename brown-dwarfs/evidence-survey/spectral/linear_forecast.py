"""Cross-fit a simple test on the six new dates. No extreme density ratios.

Train the weights with two independent nested integrations. Set the threshold
from that posterior predictive distribution. Validate with the other run,
rotating all three ways. Evaluate the univariate Gaussian mixtures directly
rather than fitting Gaussian tails or reusing test scores to set thresholds.
"""
import sys,csv
from pathlib import Path
import numpy as np
from scipy.special import ndtr
from scipy.optimize import brentq
from score_profiles import epochs,H,Q,project,mixture,matrices,data,D
F=D/'profiles'
def save(path,rows):
    with open(path,'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for v in rows for k in v)));w.writeheader();w.writerows(rows)
def test_noise():
    # Assignment in profile_power.historical. Map independent historical
    # 6-date extraction to indices with similar barycentric velocity.
    with open(D/'rehearsal/measurements.csv') as f:a=list(csv.DictReader(f))
    with open(D/'epochs.csv') as f:h=list(csv.DictReader(f))
    ind=[20,10,8,9,7,13];d=[r['day'] for r in a]
    assert len(d)==len(set(d))==6
    i=[d.index(h[j]['date']) for j in ind]
    Z=np.kron(np.eye(3),Q@np.eye(6)[i]@Q.T)
    assert np.max(abs(Z.T@Z-np.eye(15)))<1.e-8
    R=project(Z@np.load(D/'rehearsal/covariance.npy')@Z.T)
    S=np.array([[float(a[j][k]) for j in i] for k in ('even_ms','odd_ms')])@Q.T
    return R,S.ravel()
def build(key,scale):
    x=mixture(key[:-1],int(key[-1]))
    m=matrices(x,scale);m['rep']=x['rep']
    return m
def weights(m,rep,eval_only):
    if rep==-1:return np.exp(m['lw'])
    w=np.exp(m['lw'])*((m['rep']==rep) if eval_only else (m['rep']!=rep))
    return w/w.sum()
def distribution(m,shape,rep):
    y=m['mu']+m['B']@shape
    w=weights(m,rep,False)
    mu=w@y;d=y-mu
    C=np.einsum('a,aij->ij',w,m['G'])+(d.T*w)@d
    return y,m['G'],w,weights(m,rep,True),mu,C
def linear(a,b,shape,rep,obs=None):
    A=distribution(a,shape,rep);B=distribution(b,shape,rep)
    dif=B[-2]-A[-2]
    vec=np.linalg.solve(A[-1]+B[-1],dif)
    w=Q.T@vec
    norm=.5*np.abs(w).sum()
    if norm<1.e-11:raise ValueError('No projected mean separation')
    vec/=norm;w/=norm
    # Sum of positive weights = 1, of negative weights = -1.
    assert abs(np.sum(w))<1.e-8
    def model(q):
        x,U,p,t,m,C=q
        loc=x@vec;sd=np.sqrt((U@vec)@vec)
        assert abs(p@loc-m@vec)<1.e-7
        assert abs(p@(sd**2+(loc-p@loc)**2)-vec@C@vec)<1.e-5
        def exceed(z,train=False):return (p if train else t)@ndtr((loc-z)/sd)
        def cut(prob):
            c=brentq(lambda u:exceed(u,True)-prob,min(loc-12.*sd),max(loc+12.*sd))
            assert abs(exceed(c,True)-prob)<1.e-9
            return c
        return exceed,cut
    p,q=model(A);s,r=model(B);out={}
    for lab,prob in [('01',.01),('05',.05)]:
        cut=q(prob);other=r(1.-prob)
        out.update({'cut_'+lab:cut,'fpr_'+lab:p(cut),'power_'+lab:s(cut),
               'reverse_cut_'+lab:other,'reverse_fpr_'+lab:1.-s(other),'reverse_power_'+lab:1.-p(other)})
    out.update(projection_null_mean=A[-2]@vec,projection_alt_mean=B[-2]@vec,train_sep=dif@vec,
                null_sd=np.sqrt(vec@A[-1]@vec),alt_sd=np.sqrt(vec@B[-1]@vec))
    out.update({'w'+str(k+1):v for k,v in enumerate(w)})
    if obs is not None:
        x=vec@obs;out.update(observed=x,p_upper=p(x),p_lower=1.-s(x))
    return out
def suite(R,shape,which='observed',scale=1.,rep=-1,obs=None):
    models={k:build(k,R*scale**2) for k in ('joint0','fixed1','joint1','fixed0')}
    # An adversarial fixed-shape trajectory. Construct on the training
    # runs only and perturb it slightly toward the historical shape. A
    # perfect alignment has no linear discriminant.
    def mean(m):
        w=weights(m,rep,False)
        return w@m['mu'],np.einsum('i,ijk->jk',w,m['B'][:,:,5:])
    def difficult():
        y,U=mean(models['joint0']);f,V=mean(models['fixed1'])
        o=np.r_[np.zeros(5),np.linalg.solve(U-V,f-y)]
        return .9*o+.1*shape
    rows=[]
    experiments={'observed':shape} if obs is not None else {'zero':shape*0,'proxy':shape,'near_aligned':difficult()}
    for case,z in experiments.items():
        for a,b in [('joint0','fixed1'),('joint0','joint1'),('fixed0','fixed1')]:
            r=dict(covariance=which,scenario=case,sigma_scale=scale,null=a,alternative=b,hold=rep,
                   rms_even=np.linalg.norm(z[:5])/np.sqrt(6.),rms_odd=np.linalg.norm(z[5:])/np.sqrt(6.))
            r.update(linear(models[a],models[b],z,rep,obs))
            rows.append(r)
    return rows
def run():
    R,S=test_noise();rows=[]
    for i in (0,1,2,-1):
        for k in (.65,1.,1.75):
            rows.extend(suite(R,S,'six',k,i))
    save(F/'predictive_linear.csv',rows)
    print(len(rows))
def real(f,c,out):
    v,R=data(f,c)
    rows=[]
    for j in (-1,0,1,2):rows.extend(suite(R,v[5:],rep=j,obs=v[:5]))
    save(Path(out),rows)
    print('Each tail assumes the named predictive model, conditional on the observed profiles.')
    for r in rows[:3]:
        print(r['null'],r['alternative'],'p_upper(null)',r['p_upper'],'p_lower(alt)',r['p_lower'])
if __name__=='__main__':
    if sys.argv[1:]==['rehearse']:run()
    elif len(sys.argv)==4:real(*sys.argv[1:])
    else:raise SystemExit('Use rehearse, or supply measurements.csv covariance.npy output.csv')
