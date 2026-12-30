"""Gradient tests for G 239-25. Use identical Hipparcos, imaging and RV inputs.
No likelihood for the pixels. Compare within-dataset Bayes factors only.
"""
import anchors
from anchors import *
raw=ll.scans
table={v['transit']:v for v in read(HERE/'windows'/'g239_B_effect.csv')}
def scan(k,tags):
    z,r,m=raw(k,tags)
    if k!='g239':return z,r,m
    assert len(table)==33 and sum(t['complete']=='1' for t in table.values())==31
    sel=np.ones(len(z),dtype=bool)
    for j,(v,x) in enumerate(zip(z,r)):
        if x['body']!='B':continue
        q=table[x['transit_id']]
        ok=q['complete']=='1'
        if 'noB' in tags:sel[j]=False
        if 'classB' in tags:sel[j]=ok
        if 'cleanB' in tags:sel[j]=ok and float(q['abs_asym'])<30.
        for key in ('g','m'):
            if key+'Bias' in tags and ok:v[3]+=float(q[key+'_shift'])
        if 'gJitter' in tags:
            v[4]=math.hypot(v[4],float(q['g_shift']) if ok else 2.)
    for j,v in enumerate(z):
        if v[9] and not sel[j-1]:v[9]=0.
    z,r=[v for v,b in zip(z,sel) if b],[v for v,b in zip(r,sel) if b]
    if 'noB' in tags:
        # Integrate away the unconstrained B colour column. For a single
        # unit coefficient with its usual flat prior and zero direction,
        # any normalized Gaussian factor has exactly unit integral.
        # No parallax, orbital, kinematic or angle term is active here.
        z.append([0.,0.,0.,0.,1.,0.,1.,1.,1.,0.,0.])
        if 'unitCheck' in tags:z[-1][3:5]=30.,.005
        r.append(dict(body='B',transit_id='unit'))
    return z,r,m
ll.scans=scan
class Image(Anchored):
    def __init__(self,c,model=0):
        super().__init__(c,model)
        methods=self.tags&{'gFree','mFree','gBroad','mBroad'}
        if not methods:return
        assert self.close and not self.law and len(methods)==1
        key,=methods
        F=np.zeros((len(self.data),4))
        others=sorted(x for x in table if table[x]['complete']=='0')
        for i,r in enumerate(self.attrs):
            if r['body']=='A':continue
            t=table[r['transit_id']]
            if t['complete']=='1':F[i,0]=-float(t[key[0]+'_shift'])
            elif key.endswith('Broad'):F[i,1+others.index(t['transit'])]=2.
        assert np.any(F)
        self.xy.append(('wing',F))
        self.cols=np.ascontiguousarray(np.c_[self.cols,F])
        self.extra+=4
        assert self.extra<=12
        self.engine.ps_attach(self.ptr,self.extra,self.nhip,self.cols.ctypes.data)
        self.u=np.pad(self.u,(0,4));self.o=np.pad(self.o,(0,4))
        self.up=self.u.ctypes.data;self.op=self.o.ctypes.data
    def summarize(self,x,p,m,w,q):
        super().summarize(x,p,m,w,q)
        if 'noB' in self.tags:
            assert x['n_B']==1
            x['n_B']=0
        if self.xy and self.xy[-1][0]=='wing':x['wing_mean']=w@m[:,-4]
def invariant():
    h=Image('g239-hip-ground-faint-noB',3)
    h1=Image('g239-hip-ground-faint-noB-unitCheck',3)
    assert h.data[h.nGaia-1,3]==0 and h1.data[h1.nGaia-1,3]==30.
    u=np.random.default_rng(840).uniform(.14,.86,(300,h.dim))
    diffs=[]
    for z in u:
        q,p,o=h.get(z)
        if q<-1.e80:continue
        d,_,a=h1.get(z)
        assert abs(a[15]-30.)<1.e-7
        p[5]=45.
        e,b=h1.direct(p)
        diffs.append(max(abs(q-d),abs(d-e),abs(a[9]-b[9])))
        if len(diffs)==10:break
    assert len(diffs)>=4 and max(diffs)<.000001
    print('unit invariance',len(diffs),max(diffs))
    return max(diffs)
sr.Likelihood=anchors.Anchored=Image
if __name__=='__main__':
    if sys.argv[1]=='check':
        print('invariance',invariant())
    anchors.main()
