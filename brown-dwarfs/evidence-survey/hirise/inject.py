"""Sensitivity experiments at false velocities in the same extracted pixels.

Insert companion lines as a fraction of the smooth light in the trace. Refit
the local stellar leakage and empirical spectral terms, retaining the original
pixel cuts and precision for the main scan. Also validate the linearization
at selected lags by full new selections in the extracted trace. This is a
conditional sensitivity test. It cannot measure absolute RV accuracy or
account for errors in the transfer from detector frames to extracted flux.
"""
from search import *
from scipy.fft import next_fast_len,rfft,irfft
def fast(a):
    k=round(3.4*36);z=np.exp(-.5*(np.arange(-k,k+1)/36.)**2);z/=z.sum()
    return fftconvolve(np.pad(a,((0,0),(k,k)),mode='edge'),z[None,:],axes=1,mode='valid')
def peak(z,v0):
    i=np.flatnonzero(abs(vel-v0)<=45.)
    j=i[np.argmax(z[i])]
    shift=0.
    if j and j+1<len(z) and z[j]>max(z[j-1],z[j+1]):
        shift=.5*step*(z[j+1]-z[j-1])/(2*z[j]-z[j-1]-z[j+1])
    return vel[j]+shift,z[j]
def fit(tag,cut=.90,indices=None,full=True,part='all'):
    a=ref();l=list(objects(a));x0,obj=l[0][2]
    templates=[l[0],l[-1]]
    n=32
    # Preserve a 90 km/s scan of real noise, shifted into the off-peak regions.
    # These locations overlap. Never interpret their counts as binomial trials.
    fake=np.r_[-np.linspace(126.4,308.8,n),np.linspace(126.4,308.8,n)]
    kcheck=[9,42]
    matrices={};R={};contrib={}
    def snapshot(it,j,x,g,ok,w,A,s,star,t,sig):
        if indices is not None and it not in indices:return
        matrices[it,j]=(x,g,ok,w,A,s,star,t,sig)
    def process(extra=None):
        scores=[]
        for it,(m,dy,s) in enumerate(measurements(tag,cut,monitor=snapshot if extra is None else None,extra=extra)):
            if indices is not None and it not in indices:continue
            spec=[(x,y[:1],w[:1]) for x,y,w in s]
            scores.append(curves(gridify(spec),(x0,obj))[0])
        return np.sum(scores,axis=(0,1))
    c,b,jder=process()
    assert len(matrices)>2 and b.min()>1.e-10
    off=abs(vel)>75.;z=c/np.sqrt(b)
    med=np.median(z[off]);sd=1.4826*np.median(abs(z[off]-med))
    signal=(z-med)/sd;vs,hs=peak(signal,0.)
    if indices is None:
        with np.load(D/(tag+'_cc.npz')) as f:
            np.testing.assert_allclose(signal,f['bt1600_10_0'],atol=1.e-8)
    print(tag,part,len(matrices),'peak',vs,hs,flush=True)
    samples=[];summary=[];audit=[]
    for il,(key,spin,(sx,sy)) in enumerate(templates):
        injected={h:{} for h in kcheck}
        shape=np.zeros((len(fake),len(vel)))
        for count,((it,j),(x,g,ok,w,A,s,star,t,sig)) in enumerate(matrices.items()):
            # Same interpolation weights as gridify. Correlation of the weighted
            # flux against the scan template for every test velocity at once.
            rv=np.interp(x[None,:]-fake[:,None],sx,sy)*t
            for h in kcheck:injected[h][it,j]=rv[h].copy()
            smoothpart=fast(rv*g)
            if count==0:np.testing.assert_allclose(smoothpart[0],smooth(rv[0]*g,36.),atol=1.e-8)
            y=(rv-smoothpart*star/np.maximum(.015,s))/sig
            y-=(y[:,ok]@np.linalg.pinv(A[ok],rcond=1.e-9).T)@A.T
            y*=sig/t*w
            left=x[0]-step*ng;q=(x-left)/step;ix=q.astype(int);q-=ix
            L=ix[-1]+ng+2
            assert (np.diff(ix)>0).all()
            y1=np.zeros((len(fake),L))
            y1[:,ix]+=y*(1.-q);y1[:,ix+1]+=y*q
            t0=np.interp(left+step*np.arange(L),x0,obj)
            N=next_fast_len(L+ng+1)
            circ=irfft(rfft(y1,n=N,axis=1)*np.conj(rfft(t0,n=N)),n=N,axis=1)
            shape+=circ[:,np.arange(-ng,ng+1)]
        gain=shape/(sd*np.sqrt(b))
        info=dict(tag=tag,part=part,cut=cut,template=key,rotation=spin,scan='bt1600_10',segments=len(matrices),n=len(fake),
                  actual_v=vs,actual_score=hs,off_mad=sd)
        for amp in [0.,.01,.02,.04,.06,.08,.10,.15,.20,.30,.50]:
            bias=[];height=[]
            for h,v0 in enumerate(fake):
                vi,score=peak(signal+amp*gain[h],v0)
                bias.append(vi-v0);height.append(score)
                samples.append(dict(info,fraction=amp,reference=v0,recovered=vi,error=vi-v0,height=score))
            d=np.array(bias);z=np.array(height)
            good=(z>=4.)&(abs(d)<=5.)
            val=dict(info,fraction=amp,any4=np.mean(z>=4.),local5=np.mean(abs(d)<5.),local1=np.mean(abs(d)<1.),
                local01=np.mean(abs(d)<.10),pass4_5=np.mean(good),pass4_1=np.mean((z>=4.)&(abs(d)<=1.)),
                pass4_01=np.mean((z>=4.)&(abs(d)<=.10)),median_bias=np.median(d),q68_abs=np.quantile(abs(d),.68),
                q95_abs=np.quantile(abs(d),.95),q68_pass=np.quantile(abs(d[good]),.68) if good.any() else '',
                median_score=np.median(z))
            summary.append(val)
            if amp in (0.,.04,.1,.2):print(tag,part,key,amp,'%.2f %.2f %.2f'%(val['pass4_5'],val['q68_abs'],val['median_score']),flush=True)
        if full and il==0:
            for h in kcheck:
                for amp in [.05,.20]:
                    c1,b1,j1=process({k:amp*u for k,u in injected[h].items()})
                    v=fake[h]
                    p,h1=peak(signal+amp*gain[h],v)
                    v2,h2=peak((c1/np.sqrt(b1)-med)/sd,v)
                    audit.append(dict(info,fraction=amp,reference=v,linear=p,refit=v2,score_linear=h1,score_refit=h2))
    prefix=tag+('_'+part if part!='all' else '')
    save(prefix+'_injections.csv',summary)
    if audit:save(prefix+'_nonlinear.csv',audit)
    np.savez_compressed(D/(prefix+'_draws.npz'),data=np.array([[r[q] for q in ('rotation','fraction','reference','recovered','error','height')] for r in samples]))
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if ':' in arg:
            tag,label,ids=arg.split(':');fit(tag,indices=[int(t) for t in ids.split(',')],part=label)
        else:fit(arg)
