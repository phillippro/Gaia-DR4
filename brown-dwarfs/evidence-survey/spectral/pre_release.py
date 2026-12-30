"""Blind forecast for exposures listed in ESO dbo.raw that are still proprietary.
Only timestamps and programme metadata from the public catalogue are used.
"""
from forecast import *
def run():
    rng=np.random.default_rng(20261224)
    visits=sy.rows('future_release.csv')
    t=np.r_[T,[float(v['bjd']) for v in visits]]
    out=[];scores=[]
    for c in ['mixture','noG','scans','only1','only2','both_loose']:
        vec={}
        for m in ['E','null','CC','EC']:
            for rep in [0,1]:
                draw=mixdraw(m,rep,6144,rng) if c=='mixture' else read_post(c,m,rep)
                vec[m,rep]=project(t,draw,m,rng)[:,len(T):]
            val=np.vstack([vec[m,r] for r in [0,1]])
            for j,k in enumerate(visits+[{h:'difference' for h in visits[0]}]):
                z=val[:,j] if j<2 else val[:,1]-val[:,0]
                v=dict(case=c,model=m,date=k['date'],mjd=k['mjd'])
                for n,l in enumerate(['east','north','RV']):put(v,l,z[:,n])
                v.update(sdE=z[:,0].std(),sdN=z[:,1].std(),rho=np.corrcoef(z[:,:2].T)[0,1])
                out.append(v)
        for err in [.03,.10,.30,1.,3.]:
            fit={};test={}
            for model in ['E','null','CC','EC']:
                train=vec[model,0][:,:,:2];held=vec[model,1][:,:,:2]
                # The two-visit difference eliminates an arbitrary common zero.
                diff=train[:,1]-train[:,0]
                fit[model]=(diff.mean(0),np.cov(diff.T)+np.eye(2)*2*err**2,np.eye(2))
                test[model]=held[:,1]-held[:,0]+rng.normal(size=diff.shape)*np.sqrt(2.)*err
            for alt in ['null','CC','EC']:
                def odds(k):return logpdf(test[k],fit['E'])-logpdf(test[k],fit[alt])
                m=odds('E');d=odds(alt);a=(m>0).mean();b=(d<0).mean()
                scores.append(dict(case=c,alternate=alt,per_epoch_mas=err,n=len(d),
                              E_correct=a,other_correct=b,balanced=.5*(a+b),
                              auc=(rankdata(np.r_[m,d])[:len(m)].sum()-len(m)*(len(m)+1.)/2.)/len(m)/len(d)))
    save('blind_2026.csv',out);save('blind_2026_power.csv',scores)
if __name__=='__main__':run()
