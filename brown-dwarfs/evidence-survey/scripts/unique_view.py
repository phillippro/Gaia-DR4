"""Posterior predictive evidence from two genuinely additional publication nights.

Average likelihoods in linear units, first across independent runs within
a model, then across hypotheses and covariance laws at their prior weights.
Retain alias diagnostics *conditional* on the trajectory being around B.
"""
from cd_holdout import *
def mix_stats(g):
    z=logsumexp(floats(g,'ln_train'));final=logsumexp(floats(g,'ln_final'))
    w=np.exp(floats(g,'ln_train')-z)
    w1=np.exp(floats(g,'ln_final')-final)
    mu=np.array(floats(g,'pred_mean'))
    mean=w@mu;sd=np.sqrt(w@(floats(g,'pred_var')+(mu-mean)**2))
    return dict(z=z,new=final,q=final-z,mean=mean,sd=sd,cdf=w@floats(g,'cdf'),
        ESS=1./np.sum(w1*w1/floats(g,'ess1')),max_w=max(w1*floats(g,'wmax')))
def compute(groups,pp,pA,reps):
    def entries(source,region):
        out=[]
        for k in pp:
            for i in reps:
                for j in (2*source,2*source+1):
                    mass=(pA if j%2 else 1.-pA)
                    if not mass:continue
                    df=groups.get((k,str(i),str(j),region))
                    if df is None and region!='any':continue
                    r,=df
                    q=dict(r)
                    for key in ('ln_train','ln_final'):q[key]=float(r[key])+log(mass/(len(reps)*len(pp)))
                    out.append(q)
        return out
    r=entries(0,'any')
    ans=dict(n_law=len(pp),n_reps=len(reps),first_n=22,total_n=24,delta=float(r[0]['observed']),formal=float(r[0]['sigma']))
    z=mix_stats(r)
    a=mix_stats(entries(1,'any'))
    ln=a['z']-z['z'];new=a['new']-z['new']
    ans.update(ln22=ln,BF22=np.exp(ln),log_change=new-ln,update=np.exp(new-ln),ln24=new,BF24=np.exp(new))
    assert abs(a['q']-z['q']+ln-new)<1.e-9
    scores={0:z,1:a}
    for h in ['peak','alias','adjacent']:
        rows=entries(1,h)
        if not rows:continue
        u=mix_stats(rows)
        ans.update({h+'_before':np.exp(u['z']-a['z']),h+'_after':np.exp(u['new']-a['new'])})
        scores[h]=u
    for h,item in scores.items():
        for fact in ('q','mean','sd','cdf','ESS','max_w'):ans[fact+'_'+str(h)]=item[fact]
    if 'peak' in scores and 'alias' in scores:
        ans['peak_over_alias']=np.exp(scores['peak']['q']-scores['alias']['q'])
    return ans
def run():
    out=[]
    for (v,case),m in sorted(group(stack('spectral/unique_votes*.csv'),'data case').items()):
        reps=sorted(set(int(a['rep']) for a in m))
        if len(reps)!=4:continue
        assert max(floats(m,'gain_error'))<1e-5 and max(floats(m,'density_error'))<1e-6
        gr=group(m,'law rep model region')
        assert len([g for g in gr if g[-1]=='any'])==4*7*4
        db=data(v)
        for pool in subsets:
            for pA in [0.,.5,1.]:
                a=dict(data=v,case=case,law='+'.join(pool),pA=pA)
                b=compute(gr,pool,pA,reps)
                if set(pool)<=set(db):
                    base,focus=score(db,pool,pA)
                    assert abs(base-b['ln22'])<1e-7 and abs(focus-b['peak_before'])<1e-7
                t=[compute(gr,pool,pA,[r]) for r in reps]
                join(b,t,'ln24 log_change peak_after alias_after peak_over_alias',[min,max],['min','max'])
                out.append(dict(**a,**b))
    summary('cd_unique',out)
if __name__=='__main__':run()
