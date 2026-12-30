"""Targeted test of the published HD 13724 c period, with no duplication of RVs.

Split only the first A orbit into disjoint log-period bins. Integrate them to
recover the broad prior. The focused result is conditional. The stellar mass,
eccentricities and all other elements remain free. Compare held-out new RVs
using differences of log evidence on the same two instrument offset spaces.
"""
from draws import *
import sample,sys
from itertools import product
K='13724'
edges=[10.,130.,141.,144.,155.,1000.]
class Planet(sample.Posterior):
    def __init__(self,m,h,scale=1.,preset='base',chart=None):
        super().__init__(m,h,scale,'base',chart)
        if preset!='base':
            assert preset.startswith('planet_') and h[0]=='A'
            u=int(preset.split('_')[1])
            self.zero[0]=np.log(edges[u]);self.span[0]=np.log(edges[u+1]/edges[u])
            if len(h)>1:assert np.isclose(self.span[7],np.log(100.))
def work():
    runs=[]
    for j,b in product([1,3],range(5)):runs.append((j,b,False))
    for j in [0,1,2,3,4]:
        b=2 if 'A' in HOSTS[j] else -1
        runs.append((j,b,True))
    runs.append((4,2,False))
    return runs
def cutdata(cut):
    d=config(K)
    if cut:
        keep=d['tr']<59580.
        assert len(np.unique(d['ii'][keep]))==len(np.unique(d['ii']))
        for k in ['tr','yr','er','ii']:d[k]=d[k][keep]
        if d['ins'].shape==keep.shape:d['ins']=d['ins'][keep]
    return d
def folder(b,cut):return 'planet%d%s'%(b,'train' if cut else 'full')
def go(idx):
    rep,i=divmod(idx,len(work()));j,b,cut=work()[i]
    preset='planet_%d'%b if b>=0 else 'base'
    sample.Posterior=Planet
    sample.run(K,j,737010+idx,[660,770,1000][rep],['rwalk','rslice','rwalk'][rep],[1.,.95,1.03][rep],
        preset,None,folder(b,cut),.05,88+rep*5,data=cutdata(cut))
def collect(j,b,cut):
    supp=b==-1 and not cut
    X,M,w,z,Z,E=load(K,j,['supplement' if supp else folder(b,cut)],3 if supp else 2)
    d=dict(hd=K,cut=int(cut),model=j,bin=b,nrv=len(cutdata(cut)['tr']),z=z,nruns=len(Z),spread=np.ptp(Z),ess=ess(w),nom=np.linalg.norm(E)/len(E))
    d.update({'run%d'%(i+1):a for i,a in enumerate(Z)})
    if b!=-1:d.update(lo=edges[b],hi=edges[b+1],vol=np.log(edges[b+1]/edges[b])/np.log(100.))
    for i,t in enumerate(HOSTS[j]):
        a=orbit_values(X,M,HOSTS[j],9,i)
        for key in ('p','m','K','alpha','e','i'):
            for tag,v in zip(['16','50','84'],quant(a[key],w,[.16,.50,.84])):d[t+str(i)+'_'+key+tag]=v
        if i==0 and b!=-1:
            assert (a['p'].min()>=edges[b]) and (a['p'].max()<=edges[b+1])
            d['near_pub']=w@(abs(a['p']-142.22895)<.6)
        if t=='B':
            d['P_B142']=w@((a['p']>=141)&(a['p']<144))
            d['B_apo']=w@(a['apo']<a['limit'])
    return d
def summarize():
    rows=[collect(j,b,c) for j,b,c in work()]+[collect(j,-1,False) for j in (0,2)]
    def row(j,b,cut=False):return next(r for r in rows if (r['model'],r['bin'],r['cut'])==(j,b,int(cut)))
    out=[]
    for j in (1,3):
        base=j-1
        b=[row(j,k) for k in range(5)]
        assert np.isclose(sum(r['vol'] for r in b),1.)
        z=logsumexp([r['z']+np.log(r['vol']) for r in b])
        for r in b:r['p_bin']=np.exp(r['z']-z)*r['vol']
        assert np.isclose(sum(r['p_bin'] for r in b),1.)
        mass=logsumexp([r['z']+np.log(r['vol']) for r in b[1:4]])-np.log(sum(r['vol'] for r in b[1:4]))
        out.append(dict(test='first_A',den=base,num=j,A_full=z-row(base,-1)['z'],A_130_155=mass-row(base,-1)['z'],
             A_141_144=row(j,2)['z']-row(base,-1)['z'],p141_144=row(j,2)['p_bin'],pub_in_141_144=row(j,2)['near_pub']))
    for j,k in [(1,0),(3,2),(2,0),(3,1),(4,1),(3,4)]:
        def get(model,cut):return row(model,2 if 'A' in HOSTS[model] else -1,cut)
        v=[get(j,cut)['z']-get(k,cut)['z'] for cut in (False,True)]
        r=dict(test='focused',den=k,num=j,lnBF_full=v[0],lnBF_early=v[1],held_RV=v[0]-v[1])
        for trial in ['run1','run2']:
            r[trial+'_held']=(get(j,False)[trial]-get(k,False)[trial])-(get(j,True)[trial]-get(k,True)[trial])
        out.append(r)
    write('host137',rows);write('host137_odds',out)
if __name__=='__main__':
    if sys.argv[1]=='summary':summarize()
    else:go(int(sys.argv[1]))

