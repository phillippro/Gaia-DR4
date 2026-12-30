"""Independent injection check at a fixed, pre-existing B-only search threshold.
This repeats only the low-dimensional periodogram. No new wide-orbit fits.
"""
from positions import *
from scipy.special import betaincinv
from counts import upper
import time
def simulate(k,n,stream,benchmark=False):
    a=Track(k)
    test=one(TESTS,key=k,mode='solo')
    assert int(test['passed'])==0
    cut=float(test['cut'])
    # A completely separate fit to B. Additional motion confined to A
    # cancels from this statistic without assuming a stellar planet prior.
    scale=1/np.sqrt(a.lam+.2**2+float(test['jB'])**2)
    f=np.linspace(1/300.,1/10.,int(test['nfreq']))
    h=T*np.outer(f,a.t);c=np.cos(h);s=np.sin(h)
    Y=np.stack((a.u*c,a.u*s,a.v*c,a.v*s),axis=-1)
    Q=np.linalg.qr((a.R*scale).T@Y,mode='reduced')[0]
    qmat=np.ascontiguousarray(Q.transpose(0,2,1).reshape(len(f)*4,-1).T)
    def project(x):
        return (x@qmat).reshape(len(x),len(f),4)
    def dot(x,y):
        return np.einsum('ijk,ijk->ij',x,y)
    y=project((a.r*scale)[None,:])
    assert abs(dot(y,y).max()-float(test['dB']))<1.e-5
    sd=zlib.crc32(('population-b-only-'+k+'-'+str(stream)).encode())
    gen=np.random.default_rng(sd)
    names=['null','oneMJ','q03','q03to10','q05to10','q08to10','q10']
    if benchmark:names=['null','analog']
    out={name:0 for name in names}
    for i in range(0,n,128):
        l=min(128,n-i)
        r=gen.random((l,8))
        X=a.motion(r,277.59,277.59) if benchmark else a.motion(r,100.,300.)
        X[r[:,7]<.5]*=-1.
        N=gen.normal(size=(l,len(a.r)))
        noise=project(N)
        signal=project((X@a.R)*scale)
        aa=dot(noise,noise);bb=2.*dot(noise,signal);cc=dot(signal,signal)
        fractions=[0.,1./a.mb,.03,.03*(.1/.03)**r[:,6],.05*2.**r[:,6],.08*1.25**r[:,6],.10]
        if benchmark:fractions=[0.,.4/a.mb]
        for label,q in zip(names,fractions):
            q=np.asarray(q).reshape(-1,1)
            peak=np.max(aa+q*(bb+q*cc),axis=1)
            if not i:
                direct=project(N+(q*X@a.R)*scale)
                assert max(abs(peak-dot(direct,direct).max(1)))<1.e-6
            out[label]+=np.count_nonzero(peak>cut)
    return [dict(key=k,law=name,seed=sd,low=277.59 if benchmark else 100,high=277.59 if benchmark else 300,n=n,above=m,efficiency=m/n,
                cut=cut,max_gain=test['dB'],exceed=int(test['passed'])) for name,m in out.items()]
def summarize(rows):
    out=[]
    for label in sorted(set(x['law']for x in rows)):
        data=[x for x in rows if x['law']==label]
        assert len(data)==len({x['key']for x in data})==len(META)
        assert all(int(x['exceed'])==0 for x in data)
        power=np.array([float(x['efficiency']) for x in data])
        hits=np.array([int(x['above'])for x in data])
        n=np.array([int(x['n'])for x in data])
        safe=np.zeros(len(data))
        ok=hits>0
        # Lower one-sided Clopper-Pearson bounds with family error 0.005
        # across the targets within a single hypothesis.
        safe[ok]=betaincinv(hits[ok],n[ok]-hits[ok]+1,.005/len(data))
        out.append(dict(law=label,n_target=len(data),trials=sum(n),total_above=sum(hits),
                expected=sum(power),all_miss=math.prod(1.-power),lower_sum=sum(safe),
                upper95=upper(power),upper95_mc=upper(safe,.045),
                first_half=upper([float(x['efficiency'])for x in data if META[x['key']]['group']!='cold']),
                drop_three=upper([float(x['efficiency'])for x in data if x['key']not in ('g210','j0719','lhs')])))
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--n',default=4096,type=int)
    p.add_argument('--keys',default='all')
    p.add_argument('--stream',default=1,type=int)
    args=p.parse_args()
    rows=[];start=time.monotonic()
    for k in sorted(META)if args.keys=='all'else args.keys.split(','):
        group=simulate(k,args.n,args.stream);rows.extend(group)
        print(k,*(round(r['efficiency'],4)for r in group),round(time.monotonic()-start,1),flush=True)
    if args.keys=='all':
        save(O/'matched_draws.csv',rows)
        save(O/'matched_limits.csv',summarize(rows))
