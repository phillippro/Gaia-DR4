"""Second, exploratory experiment. Train on noise, scan, orbit and scan+orbit.
Choose the conditional peak if, given orbit, the mixed class has the higher score.
No period label from any real catalog is used here.
"""
import sys,os,json,time,csv
from pathlib import Path
CALLDIR=Path.cwd()
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'epoch'))
import run as R
from run import np
import joblib
os.chdir(D)
def array(d):
    e=d['epochs']
    a=np.column_stack([e[n] for n in ['t_ast_yr','psi','plx_factor','ast_err','ast_obs']]).astype(float)
    a[:,3]*=float(d['summary']['k'])
    if not np.isfinite(a).all() or np.any(a[:,3]<=0) or len(a)<16 or np.ptp(a[:,0])<1:raise ValueError('bad data')
    return a
def getdata(arrays,samples,seed):
    R.M=samples; temp=[];start=time.monotonic()
    for i,(sid,a) in enumerate(arrays.items()):
        r=np.random.default_rng(np.random.SeedSequence([seed,int(sid)]))
        Y,y,P,e,A=R.simulations(a,r,True)
        # The last series in Y is the observed data. Keep it separate.
        X=R.feats(a,Y)
        temp.append((X,y,P,e,A,np.full(len(y),sid)))
        if i%12==0:print('simulated',i+1,'of',len(arrays),'sources',round(time.monotonic()-start,1),flush=True)
    X,y,P,e,A,ID=[np.concatenate(v) for v in zip(*temp)]
    return X,y,P,e,A,ID
def base():
    a=np.load('../epoch/cadences.npz')
    d=list(csv.DictReader(open('../epoch/split.csv')))
    return [{r['source_id']:a[r['source_id']] for r in d if r['split']==s} for s in ['train','validation','test']]
def train():
    tr,va,_=base()
    X,y,P,e,A,ID=getdata({**tr,**va},128,17246)
    is_train=np.isin(ID,list(tr))&(y>=0)
    valid_neg=np.isin(ID,list(va))&(y>=0)&(y<2)
    m=R.classifier();m.fit(X[is_train],y[is_train])
    v=m.predict_proba(X[valid_neg])
    th={'ML4':R.threshold(v[:,2:].sum(1)),'delta':R.threshold(X[valid_neg,5]),'rescan':R.threshold(X[valid_neg,11])}
    (D/'cuts.json').write_text(json.dumps(th,indent=2))
    joblib.dump(m,D/'mixed.joblib',compress=3)
    print('frozen',th,'n train',sum(is_train),'control negatives',sum(valid_neg))
def evaluate(pilot=False):
    m=joblib.load('mixed.joblib'); th=json.load(open('cuts.json'))
    if pilot:
        arrays=base()[2]
    else:
        dataset=json.load(open('../newtest/SB20.json'))
        arrays={}
        for sid,d in dataset.items():
            try:arrays[sid]=array(d)
            except ValueError:print('skip',sid)
    assert not set(arrays)&set().union(*[set(t) for t in base()[:2]])
    prefix='pilot_' if pilot else ''
    print('Independent templates',len(arrays),flush=True)
    X,y,P,e,A,ID=getdata(arrays,128 if pilot else 32,45810)
    s=m.predict_proba(X)
    score=s[:,2:].sum(1)
    use_clean=s[:,3]>s[:,2]
    best=np.where(use_clean,X[:,17],X[:,16])
    np.savez_compressed(prefix+'challenge.npz',X=X,y=y,Pinj=P,e=e,A=A,source=ID,prob=s)
    neg=(y==0)|(y==1);pure=y==2;mix=y==3
    rows=[]
    for name,v,p in [('delta',X[:,5],X[:,16]),('rescan',X[:,11],X[:,17]),('ML4',score,best)]:
        take=v>=th[name];ok=np.abs(p/P-1)<.05
        d={'name':name,'n0':neg.sum(),'fp':take[neg].sum(),'fpr':take[neg].mean()}
        for k,q in [('pure',pure),('mixed',mix),('all',pure|mix)]:
            d[k+'_n']=q.sum();d[k+'_tp']=take[q].sum();d[k+'_tpr']=take[q].mean()
            d[k+'_correct']=(take&ok)[q].sum();d[k+'_recovery']=(take&ok)[q].mean()
        rows.append(d);print(d,flush=True)
    R.write(prefix+'challenge.csv',rows)
    R.write(prefix+'blind.csv',[dict(source_id=ID[i],noise=s[i,0],scan=s[i,1],orbit=s[i,2],mixed=s[i,3],score=score[i],
           accepted=int(score[i]>=th['ML4']),raw=X[i,16],clean=X[i,17],adopt=best[i],original_gain=X[i,4],conditional_gain=X[i,11],
           baseline_delta=int(X[i,5]>=th['delta']),baseline_rescan=int(X[i,11]>=th['rescan'])) for i in np.where(y==-1)[0]])
if __name__=='__main__':
    if sys.argv[1]=='train':train()
    elif sys.argv[1]=='test':evaluate()
    elif sys.argv[1]=='pilot':evaluate(True)
    else:raise ValueError('train, pilot or test')
