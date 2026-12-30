"""Refit wide pairs with independent sensitivity tests of the mass scale
and of the Gaia image selection. The paired and additional catalogues have
different input paths and velocity conventions. Switch them by target.
"""
import mass_profile as mp
from analysis import *
orig_ground=ex.ground
import anchors
from anchors import Anchored,reference
from functools import lru_cache
new={x['key'] for x in LIST}
ages={'hd107692':(1.11,80.),'hd37216':(.8543,80.)}
scan0=ll.scans
@lru_cache(None)
def table(k):
    return {x['transit']:x for x in read(HERE/'windows'/(k+'_B_effect.csv'))}
def apply(t,tags):
    if 'sharpW' in tags:return abs(float(t['shift']))<1500.
    if 'flagW' in tags:return float(t['abs_asym'])>=3.
    return True
def screen(k,tags):
    rows,obs,cm=scan0(k,tags)
    ok=np.ones(len(obs),bool)
    for i,(z,x) in enumerate(zip(rows,obs)):
        if x['body']!='B':continue
        t=table(k)[x['transit_id']]
        grade=t['complete']=='1'
        if 'xpBoth' in tags:
            # Split by availability alone. Neither brightness nor an
            # astrometric residual is thresholded in this comparison.
            ok[i]=all(np.isfinite(float(x[s+'_flux'] or 'nan')) for s in ('bp','rp'))
        if 'trimW' in tags:ok[i]=not grade or float(t['abs_asym'])<3.
        if 'clearW' in tags:ok[i]=grade and float(t['abs_asym'])<3.
        if 'geomW' in tags:ok[i]=abs(float(t['shift']))>=1500.
        if 'gBias' in tags and grade and apply(t,tags):z[3]+=float(t['g_shift'])
        if 'mBias' in tags and grade and apply(t,tags):z[3]+=float(t['m_shift'])
        if 'wScale' in tags and grade:z[4]=math.hypot(z[4],float(t['med_asymmetry'])*.5)
    for i,z in enumerate(rows):
        if z[9] and not ok[i-1]:z[9]=0.
    chosen=[x for x,s in zip(obs,ok) if s]
    assert sum(x['body']=='B' for x in chosen)>=10
    return [r for r,s in zip(rows,ok) if s],chosen,cm
ll.scans=screen
ll.lib=lambda:fn('aprofile.so')
def select(case):
    k,tags=parse(case)
    ll.D=ex.D=I if k in new else ll.P/'input'
    ll.setup=anchors.a.setup if k in new else original
    ex.ground=anchors.ground if k in new else orig_ground
    return k in new
class Fit(Anchored):
    def __init__(self,c,model=0):
        select(c)
        k,tags=parse(c);orig=ll.SCALES[k]
        if 'aged' in tags:ll.SCALES[k]=ages[k]
        if 'mass75' in tags:ll.SCALES[k]=orig[0],75.
        try:super().__init__(c,model)
        finally:ll.SCALES[k]=orig
        assert not self.close and not self.law and self.K in (15,19)
        if 'aged' in tags:
            np.testing.assert_allclose([self.meta[2],J*self.meta[3]],ages[k],atol=1.e-10)
        modes=tags&{'gFree','mFree','gBroad','mBroad','edgeW'}
        if not modes:return
        name,=modes
        W=np.zeros((len(self.data),4))
        for i,x in enumerate(self.attrs):
            if x['body']!='B':continue
            t=table(k)[x['transit_id']]
            if t['complete']=='1':
                if not apply(t,tags):continue
                if name=='edgeW':W[i,0]=.5*float(t['med_asymmetry'])
                else:W[i,0]=-float(t[name[0]+'_shift'])
            elif name.endswith('Broad'):
                other=sorted(m for m,g in table(k).items() if g['complete']=='0')
                assert len(other)<=3
                W[i,1+other.index(x['transit_id'])]=4.
        self.xy.append(('wing',W))
        self.extra+=4;assert self.extra<=(16 if self.K==15 else 12)
        self.cols=np.ascontiguousarray(np.c_[self.cols,W])
        self.engine.ps_attach(self.ptr,self.extra,self.nhip,self.cols.ctypes.data)
        self.u=np.pad(self.u,(0,4));self.o=np.pad(self.o,(0,4))
        self.up=self.u.ctypes.data;self.op=self.o.ctypes.data
    def summarize(self,x,p,m,w,q):
        super().summarize(x,p,m,w,q)
        if self.xy and self.xy[-1][0]=='wing':x['wing_mean']=w@m[:,-4]
        x['assumed_star']=self.meta[2];x['assumed_secondary']=self.meta[3]*J
sr.ROOT=HERE.parent/'outputs'/'contrast';sr.S=HERE/'contrast'
mp.choose=select;mp.out=sr.S/'profiles'
mp.independent=reference;mp.Fit=sr.Likelihood=anchors.Anchored=Fit
if __name__=='__main__':
    act=sys.argv[1];cs=sys.argv[2].split(',')
    ix=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
    if act=='check':
        v=[u for c in cs for u in mp.proof(c,4)]
        write(HERE/sys.argv[3],v)
        print(len(v),max(x['err_dense'] for x in v))
    elif act=='mass':
        r,i=divmod(ix//2,len(cs));j=ix%2
        mp.run(cs[i],r,j,int(sys.argv[3]),sys.argv[4])
    elif act=='lower':
        r,i=divmod(ix//2,len(cs))
        sr.one(cs[i],ix%2,r,int(sys.argv[3]))
        mp.run(cs[i],r,ix%2,int(sys.argv[4]),sys.argv[5])
    elif act=='posterior':anchors.main()
    else:anchors.a.main()
