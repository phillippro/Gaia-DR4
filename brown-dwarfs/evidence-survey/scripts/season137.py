"""HD 13724. Distinguish the two stellar periods, the year, and the B orbit.

For the primary comparison vary the prior scale of *one* jitter (HARPS) from
90 to 5 m/s. Every jitter remains log uniform over [scale/4,4*scale].
Use the same CORALIE, HARPS, PFS, MIKE and Gaia nights in every model,
with optional subset controls. The 142 d window was chosen from published
work. All other narrow regions are diagnostics chosen after seeing the data.
"""
import os,sys
os.environ['BD_SEASON']='1'
from stellar import Stellar,Model,lib,ct,ptr,dbl,HOSTS,D
from draws import *
import sample
from ratio import ratio,insert,drop
os.environ['BD_LINKS']='surface'
import map_fit
os.environ['BD_LINKS']='activity'
K='13724'
period={'c':(141.,144.),'d':(338.,354.),'y':(354.,380.),'z':(860.,1000.),'a':(10.,1000.),'g':(198.,209.),'h':(10.17,10.30)}
bounds=[10.,130.,141.,144.,155.,300.,338.,354.,380.,860.,1000.]
blocks=list(zip(bounds,bounds[1:]))
for i,b in enumerate(blocks):
    if b not in period.values():period[str(i)]=b
partition=[next(k for k,v in period.items() if v==b) for b in blocks]
assert np.isclose(sum(np.log(h/l) for l,h in blocks),np.log(100.))
def model(name):
    v='' if name=='n' else ''.join('B' if c=='b' else 'A' for c in name)
    return HOSTS.index(v)
def make(s,center=0):
    noise,_,field=s.partition('+')
    noise,sep,glitch=noise.partition('bad')
    noise,correct,extra=noise.partition('fix')
    if field:d=map_fit.config_map(field,'main',center)
    else:d=config(K)
    d['jprior'][d['ins']=='HARPSpre']=dict(old=90.,wide=12.).get(noise,5.)
    # Input order is the velocity order, including the pre-2014 instruments.
    with open(D/'inputs/activity13724.csv') as f:raw=list(csv.DictReader(f))
    linekeys=['BIS','FWHM','contrast','Halpha','CRX','dLW']
    channels={k:np.full(len(d['tr']),np.nan) for k in linekeys}
    for r in raw:
        j,=np.flatnonzero((d['ins'][d['ii']]==r['inst'])&(abs(d['tr']-float(r['t']))<1.e-8))
        for k in channels:
            if r[k]:channels[k][j]=float(r[k])
    ins=d['ins'][d['ii']]
    # Keep the original public data intact. This only changes one copy of
    # the C14 night. Uncertainty reflects interpolation of the FP drift,
    # in addition to photon error and to the fitted C14 jitter.
    d['higha']=noise.endswith('X')
    noise=noise.rstrip('X')
    if correct:
        with open(D/'inputs/coralie_delta.csv') as z:adj,=csv.DictReader(z)
        assert extra in ('10','20','40') and adj['star']=='HD13724'
        mask=(ins=='C14')&(np.abs(d['tr']-float(adj['t']))<.01)
        assert mask.sum()==1 and abs(d['yr'][mask][0]-float(adj['rv']))<1.e-5
        assert abs(d['er'][mask][0]-float(adj['error']))<1.e-5
        for z in ('er','yr'):d[z]=d[z].copy()
        d['yr'][mask]-=float(adj['sub_weighted'])
        d['er'][mask]=np.hypot(d['er'][mask],float(extra))
    keep=np.ones(len(ins),bool)
    if noise.endswith('early'):keep=d['tr']<59580.
    elif noise.endswith('onlyC'):keep=np.isin(ins,['C98','C07','C14','Gaia'])
    elif noise.endswith('noC'):keep=~np.isin(ins,['C98','C07','C14'])
    elif noise.endswith('noH'):keep=ins!='HARPSpre'
    elif noise.endswith('noP'):keep=~np.isin(ins,['PFS1','PFS2'])
    elif noise.endswith('no14'):keep=ins!='C14'
    elif noise.endswith('no98'):keep=ins!='C98'
    elif 'drop' in noise:
        omit=[('PFS1',57265),('C14',58320),('MIKE',54483),('HARPSpre',54736),('HARPSpre',53310)]
        sel=noise.split('drop')[1]
        assert sel and len(set(sel))==len(sel)
        for z in sel:
            label,night=omit[int(z)]
            mask=(ins==label)&(d['tr'].astype(int)==night)
            assert mask.sum()==1
            keep&=~mask
    if not np.all(keep):
        inds,d['ii']=np.unique(d['ii'][keep],return_inverse=True)
        for q in ('tr','yr','er'):d[q]=d[q][keep]
        for q in ('ins','jprior','j0'):d[q]=d[q][inds]
        channels={k:v[keep] for k,v in channels.items()}
    A=np.zeros((len(d['tr']),12));description=[]
    for j,inst in enumerate(d['ins']):
        g=d['ii']==j;t=d['tr'][g];dt=np.r_[0.,np.diff(t)]
        assert np.min(dt)>=0
        dec=np.exp(-dt/10.)
        A[g,0]=dec;A[g,2]=dec**2
        if inst=='Gaia':continue
        design=[]
        if noise.startswith(('act','both')):
            for k,v in channels.items():
                a=v[g];ok=np.isfinite(a)
                if sum(ok)<7:continue
                val=a[ok];med=np.median(val)
                scale=max(1.4826*np.median(abs(val-med)),.3*np.std(val))
                if scale==0:continue
                x=np.zeros(len(a));x[ok]=np.clip((val-med)/scale,-4,4)
                design.append(4.*x)
                description.append(dict(s=s,inst=inst,channel=k,n=len(val),location=med,scale=scale,clipped=sum(abs(x)==4)))
        if noise.startswith(('year','both')):
            v=2*np.pi*(t-51544.5)/365.25636
            design.extend([5.*np.sin(v),5.*np.cos(v)])
        if design:
            assert len(design)<=8
            A[g,3]=len(design);A[g,4:4+len(design)]=np.stack(design,axis=1)
    d.update(features='',spin=(np.inf,10.),act=A,basis=description,field=field,setting=s)
    if sep:
        assert os.environ.get('BD_BADNIGHT')=='1'
        d['glitch']=np.where(d['ins']=='Gaia',0.,float(glitch))
    return d
def build(d):
    m=Stellar(K,data=d)
    if 'glitch' in d:
        lib.contamination.argtypes=[ptr,ptr,ct.c_int];lib.contamination.restype=None
        lib.contamination(m.ptr,addr(d['glitch']),m.nj)
    if d['field']:
        lib.set_hill.argtypes=[ptr,dbl];lib.set_hill.restype=None
        lib.set_hill(m.ptr,.4)
    return m
class Windows(sample.Posterior):
    def __init__(self,m,h,scale,preset,chart=None):
        super().__init__(m,h,scale,'base',chart)
        assert h==HOSTS[model(preset)]
        for j,c in enumerate(preset):
            if c in 'nb':continue
            a,b=period[c]
            self.zero[7*j]=np.log(a);self.span[7*j]=np.log(b/a)
            if m.d.get('higha',False):self.span[7*j+2]=.95
        self.preset=preset
def folder(s,name):return 'seasons/'+s.replace('+','_')+'/'+name
def fit(s,name,rep,nlive):
    assert rep<9
    seed=13024000+int.from_bytes(__import__('hashlib').sha256((s+'/'+name).encode()).digest()[:3],'big')*10+rep
    sample.Model=lambda k,drop=None,data=None:build(data)
    sample.Posterior=Windows
    sample.run(K,model(name),seed,nlive,['rwalk','rslice','rwalk'][rep%3],[1.,.94,1.06][rep%3],name,None,folder(s,name),
               .045,74+6*(rep%4),data=make(s,rep%3))
    summ(s,name,rep)
def source(s,name,rep):
    a=sorted(list_results(K,model(name),[folder(s,name)]),key=lambda x:x[1]['seed'])
    match,=[r for r in a if (int(r[1]['seed'])-13024000)%10==rep]
    return match
def sid(s):return s.replace('+','_')
def summ(s,name,rep):
    fn,c=source(s,name,rep);d=make(s,rep%3)
    with np.load(fn) as f:
        w=probability(f['lw']);X=f['x'];M=f['meta']
    h=HOSTS[model(name)];q=9+7*len(h)
    r=dict(setting=s,name=name,rep=rep,nrv=len(d['tr']),nim=len(d['ti']),h=h,seed=c['seed'],lnZ=c['logz'],err=c['err'],ess=c['ess'],
            maxlog=c['logmax'],maxphys=max(M[:,21]),live=c['nlive'],jac=c['jacobian_error'])
    def rec(y,key):
        for p,z in zip(('05','16','50','84','95'),quant(y,w,[.05,.16,.50,.84,.95])):r[key+'_'+p]=z
    for j,k in enumerate(d['ins']):rec(X[:,q+6+j],'j'+k)
    for k,a in [('a',0),('e',1),('mB',5),('plx',7),('rv',16),('scan',15)]:rec(M[:,a],k)
    if d['field']:rec(X[:,q],'i_floor');rec(X[:,q+4],'i_offset')
    for j,t in enumerate(h):
        u=orbit_values(X,M,h,9,j);label='B' if t=='B' else 'A'+str(j)
        for k in ('p','K','m','e','i','alpha'):rec(u[k],label+k)
        if t=='A':
            r[label+'_above80']=w@(u['e']>.8)
            r[label+'_above90']=w@(u['e']>.9)
            r[label+'_near142']=w@(abs(u['p']-142.22895)<.6);r[label+'_near346']=w@(abs(u['p']-346.)<3)
        else:r['B_stable']=w@(u['apo']<u['limit'])
    write('ssfit_'+sid(s)+'_'+name+'_'+str(rep),[r])
def test():
    rng=np.random.default_rng(94340);rows=[]
    for s in ('old','clean','act','year','both','early','onlyC','noC','noH','noP','no14','no98','wide','clean+first','both+first'):
        d=make(s);m=build(d)
        if s=='both':write('ss_basis',d['basis'])
        prev=None
        for name in ['n','c','b','cb','d','cd','cdb']:
            h=HOSTS[model(name)]
            obj=Windows(m,h,1.,name,prev);prev=obj.chart
            jac=obj.verify();q=obj.q;errs=[];chi=[];v=[]
            L,X=obj.batch(rng.uniform(.3,.7,(22,obj.dim)),True)
            for z in X[np.flatnonzero(np.isfinite(L))[:3]]:
                mu=m.predict(z[:q],h)[0]
                val,meta=m.score(z[:q],h,z[q:])
                if not d['field']:chi.append(abs(val-m.chi(z[:q],z[q:],h)[-1]))
                terms=m.terms(mu[m.rcol],z[q:])
                v.append(max(abs(terms.sum(0)-meta[[16,19]])))
                C=m.R(z[q:])
                for j,k in enumerate(d['ins']):
                    g=d['ii']==j;b=(mu[m.rcol]-d['yr'])[g];H=np.linalg.cholesky(C[np.ix_(g,g)])
                    y,u=np.linalg.solve(H,np.c_[b-np.mean(b),np.ones(len(b))]).T
                    r=y-u*((u@y)/(u@u))
                    errs.append(max(abs(terms[j]-[r@r,2*np.log(np.diag(H)).sum()+np.log(u@u)])))
            assert v and max(v)<2.e-5 and max(errs)<2.e-5 and max(chi or [0])<2.e-3,(s,name,v,max(errs),chi)
            rows.append(dict(s=s,name=name,jac=jac,chi=max(chi or [0]),rv=max(errs),terms=max(v),n=d['act'].shape[0]))
        print(rows[-1],flush=True)
    write('ss_check',rows)
def job(task,sets,names,nlive,offset=0):
    sel=sets.split(',');types=names.split(',') if names!='bins' else [z+j for z in partition for j in ('','b')]
    j,i=divmod(task,len(types));rep,a=divmod(j,len(sel))
    fit(sel[a],types[i],rep+offset,nlive)
if __name__=='__main__':
    if sys.argv[1]=='test':test()
    elif sys.argv[1]=='fit':job(int(sys.argv[2]),sys.argv[3],sys.argv[4],*map(int,sys.argv[5:]))
    else:raise ValueError(sys.argv[1])
