"""Small source-blocked injection benchmark for Gaia along-scan series.
Run: python run.py. Input cadences.npz. See README.md for the exact experiment.
"""
import os
for v in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[v]='1'
import csv,json,sys,time
from pathlib import Path
import numpy as np,scipy,sklearn
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import confusion_matrix,roc_auc_score
os.chdir(Path(__file__).resolve().parent)
SEED=20261221
M=128
TARGET=.01
LABELS=('null','scan','orbit')
FEATURES=('chi5nu','absmax_fraction','scan_gain','accel_gain','peak_gain','delta_scan','detrended_orbit_chi2nu','peak_fraction','scan_fraction','runner_gap','gap_fraction','conditional_gain','clean_fraction','clean_chi2nu','clean_gap','period_shift','period','clean_period','top_ratio','peak_above_median','scan_at_peak')
KEYS=('peak_gain','delta_scan','rescan_peak','ml')
def write(path,rows):
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def orbit(t,s,c,P,e,phi,i,omega,node):
    """Unit apparent AL orbit. i=cos(inclination)."""
    x=(t[:,None]*365.25*2*np.pi/P+phi)%(2*np.pi)
    E=np.full_like(x,np.pi)
    for j in range(14):E-=(E-e*np.sin(E)-x)/(1-e*np.cos(E))
    assert np.max(np.abs(E-e*np.sin(E)-x))<1e-8
    X=np.cos(E)-e;Y=np.sin(E)*np.sqrt(1-e*e)
    u=np.cos(omega)*X-np.sin(omega)*Y;v=i*(np.sin(omega)*X+np.cos(omega)*Y)
    return c[:,None]*(np.cos(node)*u-np.sin(node)*v)+s[:,None]*(np.sin(node)*u+np.cos(node)*v)
def simulations(a,rng,stress):
    t,ang,pf,sigma,real=a.T
    ycode=np.repeat(np.arange(4 if stress else 3),M); n=len(ycode);size=len(t)
    U=lambda:rng.uniform(0,2*np.pi,n)
    P=np.exp(rng.uniform(np.log(10),np.log(4000),n));e=rng.uniform(0,.9,n)
    A=np.exp(rng.uniform(np.log(.45),np.log(8),n));As=np.exp(rng.uniform(np.log(.45),np.log(8),n))
    s=np.sin(ang);c=np.cos(ang);med=np.median(sigma)
    sig=orbit(t,s,c,P,e,U(),rng.uniform(-1,1,n),U(),U())*med*A
    s3,s5=U(),U()
    scan=med*As*(np.cos(3*ang[:,None]+s3)+.45*np.cos(5*ang[:,None]+s5))
    g=np.r_[0,np.cumsum(np.diff(t)*365.25>4)]
    noise=rng.standard_normal((size,n))*sigma[:,None]
    noise+=.30*med*rng.standard_normal((g[-1]+1,n))[g]
    noise+=3.5*sigma[:,None]*rng.standard_normal((size,n))*(rng.random((size,n))<.01)
    # Arbitrary common astrometric offsets would lie exactly in the fitted 5p model.
    Y=noise+sig*(ycode>=2)+scan*((ycode==1)|(ycode==3))
    # Null, scan and real observations never supply a target orbit to the search.
    return np.column_stack((Y,real)),np.r_[ycode,-1],np.r_[P,np.nan],np.r_[e,np.nan],np.r_[A,np.nan]
def ortho(X):
    return np.linalg.qr(X,mode='reduced')[0]
def feats(a,Y,profiles=False):
    t,ang,pf,sig,_=a.T;w=1/sig;yy=Y*w[:,None]
    s=np.sin(ang);c=np.cos(ang);N=len(t)
    Q=ortho(np.column_stack((s,c,s*t,c*t,pf))*w[:,None])
    residual=yy-Q@(Q.T@yy)
    rss=np.square(residual).sum(0)
    def orth_clean(X):
        Z=X*w[:,None]
        return ortho(Z-Q@(Q.T@Z))
    scan=orth_clean(np.column_stack([f(k*ang) for k in (3,5) for f in (np.cos,np.sin)]))
    acc=orth_clean(np.column_stack((s*t*t,c*t*t)))
    cs=np.square(scan.T@residual).sum(0);ca=np.square(acc.T@residual).sum(0)
    # Uniform frequency grid with 5 samples per 1/span and denser sampling for P>=400d.
    f=np.unique(np.r_[np.linspace(1/4000,1/10,1+int(np.ceil((.1-1/4000)*5*np.ptp(t)*365.25))),np.geomspace(1/4000,1/400,110)])
    periods=1/f
    theta=2*np.pi*365.25*f[:,None]*t
    b=np.stack((s*np.cos(theta),c*np.cos(theta),s*np.sin(theta),c*np.sin(theta)),axis=-1)*w[None,:,None]
    b-=Q@(Q.T@b)
    def profile(mat):
        U=ortho(mat).transpose(0,2,1).copy().reshape(-1,N)
        return np.square(U@residual).reshape(len(f),4,-1).sum(1)
    raw=profile(b)
    b-=scan@(scan.T@b)
    clean=profile(b)
    idx=np.arange(len(rss))
    def best(v):
        k=v.argmax(0); h=v[k,idx];P=periods[k]
        gap=h-np.where(np.abs(periods[:,None]/P-1)>.05,v,-np.inf).max(0)
        return P,k,h,gap
    P,k,h,gap=best(raw);Pc,kc,hc,gapc=best(clean)
    # All quantities stem solely from observed/projected residuals, never injection draws.
    X=np.column_stack((rss/(N-5),np.max(residual**2,0)/rss,cs,ca,h,h-cs,(rss-h)/(N-9),h/rss,cs/rss,gap,gap/h,hc,hc/(rss-cs),(rss-cs-hc)/(N-13),gapc,np.abs(np.log(P/Pc)),P,Pc,hc/h,h-np.median(raw,0),clean[k,idx]))
    assert X.shape[1]==len(FEATURES) and np.isfinite(X).all()
    if profiles: return X,periods,raw,clean
    return X
def threshold(neg):
    # Keep at most floor(target * number of negatives), conservatively treating ties.
    z=np.sort(neg)[::-1];return float(np.nextafter(z[int(np.floor(TARGET*len(z)))],np.inf))
def ratio(v):return float(np.mean(v))
def classifier():
    return HistGradientBoostingClassifier(max_iter=100,max_leaf_nodes=15,min_samples_leaf=32,l2_regularization=1,learning_rate=.09,early_stopping=False,random_state=SEED)

def main():
    started=time.monotonic()
    dataset=np.load('cadences.npz',allow_pickle=False)
    anchors=['4373465352415301632','4144158418573343744','695887781621376']
    rng=np.random.default_rng(SEED)
    rest=sorted(set(dataset.files)-set(anchors));rng.shuffle(rest)
    order=rest+anchors
    splits=['train']*23+['validation']*6+['test']*8
    assert len(order)==len(splits)==37
    rows=[];seq=[];real=[]
    for i,(sid,split) in enumerate(zip(order,splits)):
        a=dataset[sid]; sample=np.random.default_rng(np.random.SeedSequence([SEED,i+1]))
        Y,target,P,e,A=simulations(a,sample,split=='test')
        X=feats(a,Y)
        rows.append(dict(source_id=sid,split=split,n=len(a),span_days=np.ptp(a[:,0])*365.25,median_sigma_mas=np.median(a[:,3])))
        seq.append((X[:-1],target[:-1],P[:-1],e[:-1],A[:-1],np.repeat(sid,len(X)-1),np.repeat(split,len(X)-1)))
        if split=='test':real.append((sid,X[-1]))
        if i%5==0 or i==36:print('source',i+1,'wall',round(time.monotonic()-started,2),flush=True)
    write('split.csv',rows)
    X,y,P,e,A,ids,splits=[np.concatenate(x) for x in zip(*seq)]
    train=(splits=='train');valid=(splits=='validation');test=(splits=='test')&(y!=3);stress=(y==3)
    assert set(ids[train]).isdisjoint(ids[valid]) and set(ids[test]).isdisjoint(ids[train|valid])
    clf=classifier()
    clf.fit(X[train],y[train])
    np.savez_compressed('training.npz',X=X[train],y=y[train])
    pred=clf.predict_proba(X)
    scores=dict(zip(KEYS,(X[:,4],X[:,5],X[:,11],pred[:,2])))
    neg=test&(y<2);pos=test&(y==2);chosen={};summary=[]
    by_source=[];by_bin=[]
    for k,v in scores.items():
        cut=threshold(v[valid&(y<2)])
        cut2=threshold(v[neg])
        det=v>=cut;chosen[k]=det
        # The classification score does not refine periods. Use the same blind
        # circular peak for every method except the conditional orbit rescan.
        ok=np.abs(X[:,17 if k=='rescan_peak' else 16]/P-1)<.05
        summary.append(dict(method=k,threshold_val=cut,val_false_count=int(sum(det[valid&(y<2)])),val_nneg=int(sum(valid&(y<2))),test_fp=int(sum(det[neg])),nneg=int(sum(neg)),fpr=ratio(det[neg]),fpr_single=ratio(det[test&(y==0)]),fpr_scan=ratio(det[test&(y==1)]),tp=int(sum(det[pos])),npos=int(sum(pos)),tpr=ratio(det[pos]),period_recovery=ratio(ok[pos]),accepted_correct=ratio((det&ok)[pos]),stress_tpr=ratio(det[stress]),stress_accepted_correct=ratio((det&ok)[stress]),auc=roc_auc_score(y[test]==2,v[test]),roc_test_tpr_1pct=ratio(v[pos]>=cut2),roc_test_fpr=ratio(v[neg]>=cut2)))
        for sid,_ in real:
            gm=(ids==sid)
            by_source.append(dict(method=k,source_id=sid,fp=int(sum(det[gm&neg])),nneg=int(sum(gm&neg)),tp=int(sum(det[gm&pos])),npos=int(sum(gm&pos)),correct=int(sum((det&ok)[gm&pos]))))
        for field,vals,edges in [('period_days',P,[10,100,500,1000,2000,4000]),('a_over_sigma',A,[.45,1,2,4,8]),('eccentricity',e,[0,.3,.6,.9])]:
            for lo,hi in zip(edges[:-1],edges[1:]):
                m=pos&(vals>=lo)&(vals<hi)
                by_bin.append(dict(method=k,x=field,lower=lo,upper=hi,n=int(m.sum()),tpr=ratio(det[m]),accepted_correct=ratio((det&ok)[m]),period_recovery=ratio(ok[m])))
    write('metrics.csv',summary);write('by_source.csv',by_source);write('by_bin.csv',by_bin)
    conf=confusion_matrix(y[test],pred[test].argmax(1))
    write('confusion.csv',[dict(truth=label,**{cl:int(count) for cl,count in zip(LABELS,row)}) for label,row in zip(LABELS,conf)])
    # Source resampling at fixed thresholds, conditional on the fitted classifier.
    boot=[];B=2000
    draws=np.random.default_rng(SEED+1).integers(0,len(real),(B,len(real)))
    for base in KEYS[:-1]:
        for label,mask in [('tpr',pos),('fpr',neg)]:
            diff=chosen['ml'].astype(float)-chosen[base]
            vals=np.array([diff[mask&(ids==sid)].mean() for sid,_ in real]);reps=vals[draws].mean(1)
            boot.append(dict(contrast='ml-'+base,metric=label,mean=vals.mean(),p025=np.quantile(reps,.025),p975=np.quantile(reps,.975)))
    write('paired_bootstrap.csv',boot)
    real_out=[]
    for sid,x in real:
        p=clf.predict_proba(x[None])[0]
        real_out.append(dict(source_id=sid,period_peak=x[16],period_rescan=x[17],chi5nu=x[0],scan_gain=x[2],peak_gain=x[4],ml_null=p[0],ml_scan=p[1],ml_orbit=p[2],accepted=int(p[2]>=summary[-1]['threshold_val']),outside_train_peak=int(x[4]>max(X[train,4]))))
    write('real_test.csv',real_out)
    report=dict(seed=SEED,simulations_per_source_per_class=M,train=int(train.sum()),validation=int(valid.sum()),test=int(test.sum()),test_stress=int(stress.sum()),version=[sys.version.split()[0],np.__version__,scipy.__version__,sklearn.__version__],features=FEATURES,default_labels=LABELS)
    Path('config.json').write_text(json.dumps(report,indent=2))
    np.savez_compressed('test_scores.npz',source_id=ids[test|stress],label=y[test|stress],P=np.where(y>=2,P,np.nan)[test|stress],e=np.where(y>=2,e,np.nan)[test|stress],A=np.where(y>=2,A,np.nan)[test|stress],X=X[test|stress],p=pred[test|stress])
    print('wall time',round(time.monotonic()-started,2),flush=True)
if __name__=='__main__':main()
