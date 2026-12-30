"""Diagnostics of the rare large weights in the interacting Gl 229 model.

Stored stage-one indices identify strata, independent of the second-stage
proposal. Pilot output is used only to tune fresh draws, never to truncate
the target prior. Compare potential gains for a fixed number of integrations.
"""
import common_error as cm
from bridge_pair import np,logsumexp,sys,exact,write
def score(x,h):
    return np.exp(2*logsumexp(x)-logsumexp(2*x-h)-logsumexp(h)+np.log(len(h)))
def run(m,r,tag,n=4):
    exact()
    key='base' if tag==0 else 'shared'
    label=cm.name(key,m,r,1,n)
    row,d=cm.readpair(label)
    with np.load(cm.saved/('hist_'+label+'.npz')) as g:
        i=g['idx'];lw=g['main']
        np.testing.assert_allclose(lw,g['s0' if not tag else 's300'],atol=1.e-7)
        rv=cm.velocity(d['theta'][i],d['relative'][i],d['common'][i],300.*tag,np.ones(7,bool))
        pred=cm.velocity(d['theta'][i],d['relative'][i],d['wide'][i],300.*tag,np.ones(7,bool))
        photo=g['main']-d['primary'][i]+d['info'][i,0]
    L=len(d['theta'])
    a=np.full(L,-np.inf);a[i]=lw
    w=np.exp(a-logsumexp(a));s=d['predictive'];o=d['sat']
    # Implied choice of proposal as a function of the raw screen value.
    q=d['stage']
    plx=d['plx']
    P=np.exp(o[:,0]);f=np.exp(o[:,1]);e=o[:,2]
    peri=(P/12.1346)**(2./3.)/(1.-f)**(1./3.)*(1.-e)
    V=np.ptp(d['vc']-d['wide'],axis=1)
    ids=np.argsort(-a)
    corrected=w**2/np.sum(w**2)
    vals=dict(P=P,f=f,inner=d['mass'],total=d['total'],plx=plx,peri=peri,e=e,ci=o[:,3],screen=s,stage=q,
              n_photo=np.std(d['im0'],axis=1),cb=np.max(abs(d['cb']),axis=1),vel=V)
    tests=dict(flat=np.zeros(L),uncap=q+.78*np.clip(s,-28.,16.),pre=q+.6*np.clip(s,-28.,12.),
        more=q+.90*np.clip(s,-26.,14.),soft=q+.50*np.clip(s,-28.,12.),
        orbit=np.clip((peri-3.)*.55,-1.,1.),cosine=-.5*o[:,3]**2,period=np.clip(np.log(P/250.),-1.,1.),
        mass=np.clip(np.log(f/.05),-2.,1.),pair=-.5*np.minimum(5.,((d['mass']-67.45)/1.4)**2))
    out=dict(m=m,rep=r,shared=tag,iteration=n,b=L,live=len(i),ess=1./(w@w),largest=w.max(),
             ess_wide=1./np.sum(np.bincount(d['sel'],weights=w)**2))
    for k,h in list(tests.items()):
        if k not in ('flat','uncap','pre','more','soft'):
            for u in ['-','+']:tests[k+u]=h*(1 if u=='+' else -1)
        out['pred_'+k]=score(a,h)
    for k,v in vals.items():
        out[k+'_p']=np.mean(v);out[k+'_w']=w@v;out[k+'_w2']=corrected@v;out[k+'_max']=v[ids[0]]
    for k,z in [('photo',photo),('drv',rv-pred),('dcp',d['info'][i,2])]:
        for suf,y in [('p',np.ones(len(i))/len(i)),('w',w[i]),('w2',corrected[i])]:
            out[k+'_'+suf]=y@z
    write('pilotmotion_%d_%d_%d_%d'%(m,r,tag,n),[out])
    print(out,flush=True)
if __name__=='__main__':
    a,b=divmod(int(sys.argv[1]),2);m,r=divmod(a,4)
    run(m,r,b,int(sys.argv[2]))

