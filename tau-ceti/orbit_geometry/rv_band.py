"""Lick velocity diagnostics conditional on each specified period. No period posterior."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
META=json.loads((ROOT/'provenance.json').read_text())
EPOCH=META['reference_epoch_jd']
BASE=10700242
N=10000

def prepare(df,tag,rng):
    d=df[df.era!='early_label8'] if tag=='omit_early8' else df
    era=d.era.replace('early_label8','CCD8') if tag=='merge_label8' else d.era
    t=d.t.to_numpy()
    x=(t-np.mean(t))/3652.5
    H=np.c_[pd.get_dummies(era,dtype=float),x]
    if tag=='quadratic':H=np.c_[H,x*x]
    y=d.rv.to_numpy()
    w=1/np.hypot(d.sigma.to_numpy(),5.) if tag!='unweighted' else np.ones(len(t))
    width=365.25 if tag=='long_blocks' else 90.
    _,groups=np.unique(np.floor((t-t.min())/width),return_inverse=True)
    B=np.eye(int(groups.max())+1)[groups]
    S=rng.choice([-1.,1.],size=(N,B.shape[1]))
    return t,H,y,w,B,S

def bounds(inputs,days):
    t,H,y,w,B,S=inputs
    angle=2*np.pi*(t-EPOCH)/days
    X=np.c_[H,np.cos(angle),np.sin(angle)]
    A=w[:,None]*X
    a=np.linalg.pinv(A)*w[None,:]
    b=a@y
    lev=(a.T*X).sum(1)
    assert np.all((lev>=0)&(lev<1))
    z=(y-X@b)/np.sqrt(1-lev)
    k=np.linalg.norm(b[-2:])
    shift=(a[-2:]*z)@B
    r=np.linalg.norm(S@shift.T,axis=1)
    q=float(np.quantile(r,.95))
    return dict(days=days,n=len(t),groups=B.shape[1],K=k,radius=q,K95=k+q,
        a_sin_i_uas=(k+q)*days*86400*1e3*META['parallax_mas']/(2*np.pi*META['au_m']))
def run():
    path=ROOT/'velocities.tsv'
    assert hashlib.sha256(path.read_bytes()).hexdigest()==META['inputs'][path.name]
    df=pd.read_csv(path,sep='\t',float_precision='round_trip')
    assert len(df)==608 and df.n.sum()==638
    out=[]
    # Reuse the exact sign draws of the six Lick analyses at every period.
    rng=np.random.default_rng(BASE)
    for tag in ['standard','long_blocks','unweighted','quadratic','omit_early8','merge_label8']:
        setup=prepare(df,tag,rng)
        rows=[dict(case=tag,**bounds(setup,j/10.)) for j in range(3736,3969)]
        if tag=='standard':
            np.testing.assert_allclose([r['K95'] for r in rows[::58]],
                [3.0681372,2.5397269,2.19600115,2.72490071,2.72667527],atol=1.e-6,rtol=0)
        med=rows[116];peak=max(rows,key=lambda k:k['K95'])
        print(tag,'at 385.2',round(med['K95'],4),'largest grid bound',round(peak['K95'],4),'at',peak['days'],'days')
        out.extend(rows)
    pd.DataFrame(out).to_csv(ROOT/'rv_band.tsv',sep='\t',index=False,float_format='%.14g')
if __name__=='__main__':run()
