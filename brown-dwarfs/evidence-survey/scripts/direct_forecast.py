"""Held-out posterior check with actual site times, exact dynamics and missing visits."""
from nbody import *
from predictive import evaluate,moments,propagate,select,helmert,rankdata,logpred,linear
import os
def readinput(k,table):
    return [r for r in csv.DictReader(open(D/'inputs'/(table+'.csv'))) if r['hd']==k]
def experiments():
    ans=[(k,j,'M%d'%j) for k in IDS for j in range(3)]
    ans+= [('206893',2,'P277'),('206893',3,'M3'),('206893',4,'M4'),('206893',2,'P500')]
    return ans
def draws(k,j,model,train=False):
    if model in ['P277','P500']:
        folder='fixed' if model=='P277' else 'period07'
        q=list(list_results(k,j,[folder]));assert len(q)==2
        path,r=q[int(not train)]
        with np.load(path) as z:
            return z['x'],z['meta'],probability(z['lw']),r['seed']
    X,U,w,*_=load(k,j,['main','slice'] if train else ['third'])
    return X,U,w,0
def process(i,n=1792):
    k,j,model=experiments()[i];m=Model(k);h=HOSTS[j]
    times=readinput(k,'scheduled');time_new=np.array([float(r['bmjd_tdb']) for r in times])
    stamp=m.nw+7*len(h)
    X,M,w,seed=draws(k,j,model)
    rng=np.random.default_rng(940871+i);ids=resamp(w,n,rng);X=X[ids];M=M[ids]
    lw=np.zeros(n);failed=np.zeros(n,dtype=int);s0=time.time()
    y=np.zeros((n,len(time_new),4));base=propagate(m,j,X,time_new)
    if k=='206893':
        _,delta,*_=translation(m)
        mix=.75
    else:
        delta=np.zeros(m.nw);mix=0.
    shifted=rng.random(n)<mix
    X[shifted,:m.nw]+=delta
    for a,x in enumerate(X):
        p,s=x[:stamp],x[stamp:]
        if not h and not m.known:y[a]=base[a];continue
        b,t=m.score(p,h,s)
        if b<-1.e90:failed[a]=1;lw[a]=-np.inf;continue
        if m.known:
            q=p.copy();q[:m.nw]-=delta
            c=m.score(q,h,s)[0]
            den=np.logaddexp(b+np.log(1.-mix),c+np.log(mix))
        else:den=b
        try:
            actual=direct(m,p,h)
            rel,A,B=direct(m,p,h,time_new)
        except (rebound.Encounter,rebound.Escape):
            failed[a]=2;lw[a]=-np.inf;continue
        W,ld=m.whiten(s)
        rk=W@(m.predict(p,h)[0]-m.y);rn=W@(actual-m.y)
        np.testing.assert_allclose(rk@rk,t[14:17].sum(),rtol=1.e-6,atol=1.e-5)
        lw[a]=b-den+.5*(rk@rk-rn@rn)
        y[a]=np.c_[rel[:,:2],B[:,2],A[:,2]]
        if a%224==0:print(k,model,a,time.time()-s0,flush=True)
    v=probability(lw)
    row=dict(hd=k,model=model,j=j,n=n,seed=940871+i,source=seed or 'third',
             proposals=len(set(ids)),failed=(failed>0).sum(),log_shift=logsumexp(lw)-np.log(n),
             ess=ess(v),max_share=v.max(),seconds=time.time()-s0)
    if 'B' in h:
        P=M[:,8+3*h.index('B')]
        row.update(p470_540=v@((P>=470.)&(P<=540.)),near277=v@(abs(P/277.59-1.)<=.05))
    out=O/'predict';out.mkdir(exist_ok=True)
    np.savez_compressed(out/(k+'_'+model+'.npz'),w=v,y=y,ix=ids,baseline=base,rep=seed)
    write('propagation_%02d'%i,[row]);print(row,flush=True)
def evaluate_many(k):
    rng=np.random.default_rng(91762+int(k))
    m=Model(k);rows=readinput(k,'scheduled')
    times=np.array([float(r['bmjd_tdb']) for r in rows]);notes=[];forecasts=[]
    training={};samples={};weights={}
    for key,j,name in experiments():
        if k!=key:continue
        X,M,w,seed=draws(k,j,name,True)
        training[name]=propagate(m,j,X[resamp(w,4096,rng)],times)
        with np.load(O/'predict'/(k+'_'+name+'.npz')) as f:
            val=f['y'];v=f['w']
            assert np.isclose(v.sum(),1.)
            samples[name]=val[resamp(v,4096,rng)]
            weights[name]=ess(v)
        for i,r in enumerate(rows):
            row=dict(hd=k,model=name,case=r['case'],epoch=r['epoch'],mjd=r['bmjd_tdb'],date=r['calendar'],ess=weights[name])
            start=0 if r['case']=='general' else 6
            for axis,lab in enumerate(['east','north','RV_B','RV_A']):
                for tag,u in [(lab,val[:,i,axis]),('delta_'+lab,val[:,i,axis]-val[:,start,axis])]:
                    for q,t in zip(['16','50','84'],quant(u,v,[.16,.50,.84])):row[tag+q]=t
            forecasts.append(row)
    comparisons=[('M0','M2'),('M1','M2'),('M0','M1')]
    if m.known:comparisons+=[('P277','P500'),('M0','P500'),('M0','P277'),('M1','M3'),('M4','M3'),('M2','M3')]
    for tag in dict.fromkeys(r['case'] for r in rows):
        ix=[i for i,r in enumerate(rows) if r['case']==tag]
        for sky,v,d in [(.1,100.,'paired'),(.3,300.,'modest'),(.05,50.,'precise'),(.075,200.,'sky_priority')]:
            sig=np.array([sky,sky,v,float(rows[0]['A_RV'])])
            ca={k0:moments(p,sig) for k0,p in training.items()}
            for skip in ([-1,0,1,2,3,4,5] if d=='paired' else [-1]):
                use=[a for n,a in enumerate(ix) if n!=skip]
                for t in evaluate(comparisons,ca,samples,sig,use,rng):
                    if skip!=-1 and t['channels']!='pair':continue
                    notes.append(dict(hd=k,case=tag,scenario=d,sky=sky,rv=v,drop=skip+1,n_dates=len(use),
                              effective=min(weights[t['lo']],weights[t['hi']]),**t))
    write('direct_scores_'+k,notes);write('direct_plan_'+k,forecasts)
def summarize0():
    for k in IDS:evaluate_many(k)
    for p in ('direct_scores','direct_plan'):
        rows=sum([read(p+'_'+k) for k in IDS],[])
        write(p,rows)
    write('propagation',sum([read('propagation_%02d'%i) for i in range(len(experiments()))],[]))
if __name__=='__main__':
    if sys.argv[1]=='summary':summarize0()
    else:process(*[int(v) for v in sys.argv[1:]])
