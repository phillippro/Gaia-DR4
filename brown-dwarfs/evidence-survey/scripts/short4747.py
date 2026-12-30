"""Resolve an intermittently sampled stellar RV mode in the HD 4747 fits.

Partition only the first A period. Reconstruct the common full prior with
log-width weights. For restricted priors the original apocentre cut and its
conditional normalization remain in orbit.cpp throughout, so a restricted
slice log Z is an integral contribution *before* multiplication by its width,
not evidence for a physically independent new model.
"""
from draws import *
from cases import case_data
import sample,sys,os
from itertools import product
K='4747'
edges=np.array([10.,18.75,19.,26.8,28.6,1000.])
def experiments():
    tasks=[]
    for state in ['season','tight23']:
        for j,b in product([1,3],[1,0,2,3,4]):tasks.append((state,j,b))
    for state in ['Keck','Coralie','early','late','season','tight23']:
        for j in [0,1]:
            if state in ['season','tight23']:continue
            tasks.append((state,j,1 if j else -1))
    for j in [0,2]:tasks.append(('tight23',j,-1))
    for j in [1,3]:tasks.append(('usual',j,1))
    return tasks
def folder(state,b):return 'stellar4747_'+state+'_'+str(b)
class Binned(sample.Posterior):
    window=-1
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        b=self.window
        if b>=0:
            assert self.h[0]=='A'
            self.zero[0]=np.log(edges[b])
            self.span[0]=np.log(edges[b+1]/edges[b])
            if len(self.h)>1:assert np.isclose(self.span[7],np.log(100.))
def prepare(state):
    full=state not in ('tight23','usual')
    assert os.environ.get("BD_LINKS")==('flex' if full else 'hill')
    d=case_data(K,'',60146.341 if state=='tight23' else 0.)
    if full:d.update(era=True,free_era=True)
    keep=np.ones(len(d['tr']),bool)
    ins=d['ins'][d['ii']]
    if state=='Keck':keep=np.char.startswith(ins,'KECK')|(ins=='Gaia')
    if state=='Coralie':keep=np.char.startswith(ins,'C')|(ins=='Gaia')
    if state=='early':keep=(d['tr']<56200.)|(ins=='Gaia')
    if state=='late':keep=(d['tr']>=56200.)|(ins=='Gaia')
    if not keep.all():
        orig,ii=np.unique(d['ii'][keep],return_inverse=True)
        for key in ['yr','er','tr']:d[key]=d[key][keep]
        for key in ['ins','j0','jprior']:d[key]=d[key][orig]
        d['ii']=ii
        assert np.all(ins[keep]==d['ins'][ii])
        assert np.all(np.bincount(ii)>5)
    return d
def fit(i):
    rep,t=divmod(i,len(experiments()))
    state,j,b=experiments()[t]
    if rep>=2 and b!=1:raise ValueError((i,b))
    d=prepare(state)
    print(state,j,b,d['ins'],np.bincount(d['ii']),flush=True)
    sample.Posterior=Binned;Binned.window=b
    sample.run(K,j,913529+i,[650,790,1080][rep],['rwalk','rslice','rwalk'][rep],
               [1.,.93,1.02][rep],'coldG' if state=='tight23' else 'base',None,folder(state,b),.044,84+rep*6,d,hill=.4 if j else 0.)
def summary():
    rows=[]
    for state,j,b in experiments()+[('season',0,-1),('season',2,-1)]:
        f='scale%02d'%(20+j) if state=='season' and j in (0,2) else folder(state,b)
        x,m,w,z,Z,E=load(K,j,[f],minruns=2)
        row=dict(state=state,model=j,bin=b,folder=f,lo=edges[b] if b>=0 else '',hi=edges[b+1] if b>=0 else '',
                 logvol=np.log(np.log(edges[b+1]/edges[b])/np.log(100.)) if b>=0 else 0.,z=z,
                 nrun=len(Z),spread=np.ptp(Z),ess=ess(w),z1=Z[0],z2=Z[1],z3=Z[2] if len(Z)>2 else '')
        nw=len(config(K)['x0'])
        assert nw==Model(K).nw
        for a,side in enumerate(HOSTS[j]):
            d=orbit_values(x,m,HOSTS[j],nw,a)
            for var in ('p','m','e','alpha','K'):
                for tag,val in zip(('16','50','84'),quant(d[var],w,[.16,.50,.84])):row[side+var+tag]=val
            if side=='A':
                row['near1888']=w@(abs(d['p']-18.88256)<.01)
                row['near277']=w@(abs(d['p']-27.7)<.3)
        rows.append(row)
    ratios=[]
    def get(s,j,b):return next(r for r in rows if (r['state'],r['model'],r['bin'])==(s,j,b))
    for state in ('season','tight23'):
        for j in (1,3):
            sets=[get(state,j,b) for b in range(len(edges)-1)]
            assert abs(np.exp([r['logvol'] for r in sets]).sum()-1.)<1.e-10
            null=get(state,j-1,-1)
            agg=lambda key:logsumexp([r[key]+r['logvol'] for r in sets])
            total=agg('z')
            for r in sets:
                r['p_bin']=np.exp(r['z']+r['logvol']-total)
                r['gain_over_null']=r['z']+r['logvol']-null['z']
            ratios.append(dict(state=state,model=j,den=j-1,lnBF=total-null['z'],lnBF1=agg('z1')-null['z1'],
                lnBF2=agg('z2')-null['z2'],total=total,den_z=null['z'],p1888=sets[1]['p_bin'],p277=sets[3]['p_bin'],
                near1888=sets[1]['p_bin']*sets[1]['near1888'],ln_slice=sets[1]['z']-null['z']))
    for s in ['Keck','Coralie','early','late']:
        num,den=get(s,1,1),get(s,0,-1)
        ratios.append(dict(state=s,model=1,den=0,ln_slice=num['z']-den['z'],ln_slice1=num['z1']-den['z1'],ln_slice2=num['z2']-den['z2'],
                           near1888=num['near1888'],total=num['z'],den_z=den['z']))
    for s in ('season','tight23'):
        vals=[r for r in ratios if r['state']==s]
        ratios.append(dict(state=s,model=3,den=1,lnBF=vals[1]['total']-vals[0]['total'],
                ln_slice=get(s,3,1)['z']-get(s,1,1)['z']))
    write('stellar4747',rows);write('stellar4747_odds',ratios)
    for r in ratios:print(r,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='summary':summary()
    else:fit(int(sys.argv[1]))
