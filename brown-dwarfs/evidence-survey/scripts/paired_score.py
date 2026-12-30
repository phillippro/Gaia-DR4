"""Validate prospective host and period tests with two distinct posterior fits.
All astrometric coordinates use mas, all velocities m/s. Normal predictive
scores are judged on separate, noisy, non-Gaussian orbit draws. Equal labels
are used to measure separability. Accuracies do not give probabilities of a moon.
"""
from paired import *
from scipy.linalg import helmert,block_diag
from scipy.special import expit
from scipy.stats import rankdata
campaigns=['general','conditional','w12_2','w12_3','w16_3']
contrasts=[('M0','M2'),('M1','M2'),('A_match','B_match'),('M1','M3'),('M4','M3'),('M0','M1'),
           ('d277','d500'),('M0','d277'),('M0','d500'),('M2','d500'),('M3','AB500')]
channels=['B-A','c-A','B-c','both','RV_A','RV_B','sky+RV_A','sky+RV_B','both+RV_A','all']
scenarios=[
 # E,N single-visit errors for B and c, velocity errors for B and A,
 # within-season correlation of B-A and c-A calibration, velocity zero points
 ('paired',.1,.1,100.,80.,1.,'global'),
 ('weak_RV',.1,.1,1000.,80.,1.,'global'),
 ('weaker_c',.1,.3,300.,80.,1.,'global'),
 ('independent',.1,.1,100.,80.,0.,'global'),
 ('precise',.05,.05,50.,40.,1.,'global'),
 ('resets',.1,.1,100.,80.,1.,'seasonal'),
 ('modest',.3,.3,300.,80.,1.,'global')]
def getpop(rep):
    bank={}
    for k in names:
        with np.load(O/'simultaneous'/(k+'_%d.npz'%rep)) as f:
            d={q:f[q] for q in ('v','y','scale','jitter','times','ref','referr','matched','source')}
            assert abs(d['v'].sum()-1.)<1.e-8 and np.isfinite(d['y']).all()
            bank[k]=d
        if k in ('M1','M2'):
            v=d['v']*d['matched'];v/=v.sum()
            bank['A_match' if k=='M1' else 'B_match']=dict(d,v=v)
    return bank
def transform(year,channel,zero):
    n=len(year);a=np.eye(6*n).reshape(n,6,-1)
    season=helmert(n) if zero=='global' else block_diag(*[helmert(sum(year==y)) for y in np.unique(year)])
    l=[]
    if channel=='B-c':l.append((a[:,:2]-a[:,2:4]).reshape(n*2,-1))
    if channel in ('B-A','both','sky+RV_A','sky+RV_B','both+RV_A','all'):l.append(a[:,:2].reshape(2*n,-1))
    if channel in ('c-A','both','both+RV_A','all'):l.append(a[:,2:4].reshape(2*n,-1))
    if channel in ('RV_B','sky+RV_B','all'):l.append(season@a[:,4])
    if channel in ('RV_A','sky+RV_A','both+RV_A','all'):l.append(season@a[:,5])
    return np.concatenate(l,axis=0)
def distribution(source,ix,g,diag,train,rng,n=3072):
    v=source['v'];Y=source['y'][:,ix].reshape(len(v),-1)
    scale=source['scale'];j=source['jitter'];D=len(diag)
    jit=np.tile([1.,1.,1.,1.,0.,0.],D//6)
    # Fresh season offsets. Different nights have independent quoted errors
    # plus a separate draw of the historical per-visit scatter in quadrature.
    if train:
        mu=v@Y;center=Y-mu
        c=center.T@(center*v[:,None])+np.diag(diag**2+jit*(v@(j*j)))+g*(v@(scale*scale))
        return mu,c
    I=resamp(v,n,rng)
    z=Y[I]+rng.normal(size=(n,D))*np.sqrt(diag**2+jit*j[I,None]**2)
    ev,R=np.linalg.eigh(g)
    assert ev.min()>-1.e-8
    use=ev>1.e-8
    return z+scale[I,None]*((rng.normal(size=(n,use.sum()))*np.sqrt(ev[use]))@R[:,use].T)
def metrics(pair,mt,y):
    lo,hi=pair
    mu0,C0=mt[lo];mu1,C1=mt[hi]
    z=np.vstack((y[lo],y[hi]))
    def logscore(mu,c):
        r=z-mu
        return -.5*(np.sum((r@np.linalg.inv(c))*r,axis=1)+np.linalg.slogdet(c)[1])
    lr=logscore(mu1,C1)-logscore(mu0,C0)
    left,right=np.split(lr,2);n=len(left)
    width=rankdata(lr)[n:].sum()-n*(n+1)/2
    # Ties are random guesses. Log score is for a Gaussian classifier only.
    good=lambda v:(np.mean(v>0.)+.5*np.mean(v==0.))
    return dict(left=good(-left),right=good(right),accuracy=.5*(good(-left)+good(right)),auc=width/n**2,
        log_gain=np.log(2.)-np.logaddexp(0.,np.r_[left,-right]).mean(),n_per=n)
def evaluate(task):
    fold,sid=divmod(task,len(campaigns));mode=campaigns[sid]
    rng=np.random.default_rng(400836+task)
    train=getpop(fold);test=getpop(1-fold)
    assert all(int(train[k]['source'])!=int(test[k]['source']) for k in train)
    a=dates();ix=np.array([i for i,r in enumerate(a) if r['mode']==mode])
    date=[a[i] for i in ix];season=np.array([int(q['season']) for q in date])
    n=len(date);ss=(season[:,None]==season).astype(float);out=[];forecast=[];summary=[]
    for name,s,c,B,A,rho,zero in scenarios:
        H=np.zeros((6,6));H[:4,:4]=np.kron([[1.,rho],[rho,1.]],np.eye(2))
        g=np.kron(ss,H);diag=np.tile([s,s,c,c,B,A],n)
        avg={k:distribution(source,ix,g,diag,True,rng) for k,source in train.items()}
        validation={k:distribution(source,ix,g,diag,False,rng) for k,source in test.items()}
        for channel in channels:
            tr=transform(season,channel,zero)
            if channel=='B-c' and rho==1.:assert np.max(abs(tr@g@tr.T))<1.e-9
            if 'RV_' in channel or channel=='all':
                for axis in [4,5]:
                    v=np.zeros(n*6);v[axis::6]=1.
                    assert np.max(abs(tr@v))<1.e-8
                    if zero=='seasonal':
                        for yy in np.unique(season):
                            assert np.max(abs(tr@(v*np.repeat(season==yy,6))))<1.e-8
            mt={k:(tr@mu,tr@C@tr.T) for k,(mu,C) in avg.items()}
            y={k:v@tr.T for k,v in validation.items()}
            for lo,hi in contrasts:
                score=metrics((lo,hi),mt,y)
                out.append(dict(mode=mode,train=fold,scenario=name,channel=channel,n=n,lo=lo,hi=hi,
                    sky_B=s,sky_c=c,vel_B=B,vel_A=A,rho=rho,velocity_offset=zero,
                    min_ess=min(ess(b[k]['v']) for b in [train,test] for k in (lo,hi)),**score))
        print(mode,fold,name,time.time(),flush=True)
    write('paired_test_%02d'%task,out)
    if task!=0:return
    for d in [train,test]:
        for name,q in d.items():
            v=q['v'];Y=q['y']
            for i,r in enumerate(a):
                y=Y[:,i]
                rec=dict(mode=r['mode'],epoch=r['index'],calendar=r['calendar'],bmjd=r['bmjd_tdb'],model=name,rep=int(d is test),ess=ess(v))
                for k,b in [('BE',y[:,0]),('BN',y[:,1]),('cE',y[:,2]),('cN',y[:,3]),
                            ('BcE',y[:,0]-y[:,2]),('BcN',y[:,1]-y[:,3]),('RV_B',y[:,4]),('RV_A',y[:,5])]:
                    for x,val in zip(('16','50','84'),quant(b,v,[.16,.5,.84])):rec[k+x]=val
                forecast.append(rec)
            for i in [-3,-2,-1]:
                y=Y[:,i];noise=rng.normal(size=len(v))*q['referr']
                rec=dict(mjd=q['times'][i],model=name,rep=int(d is test),ess=ess(v))
                for k,b in [('A',y[:,5]+q['ref']+noise),('B',y[:,4]+q['ref']+noise),('BA',y[:,4]-y[:,5])]:
                    for x,val in zip(('16','50','84'),quant(b,v,[.16,.5,.84])):rec[k+x]=val
                summary.append(rec)
    write('paired_epochs',forecast);write('paired_hirise',summary)
if __name__=='__main__':evaluate(int(sys.argv[1]))
