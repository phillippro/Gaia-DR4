"""Check how sensitivity changes with the sample-level background model.
Always select visits by a frozen rule on both targets or by projection,
never by the improvement in any trial period or fitted sky residual.
"""
import dropfit as df
from dropfit import *
from likelihood import ct
table={r['transit_id'] if 'transit_id' in r else r['transit']:r for r in read(HERE/'windows'/'hd107692_B_effect.csv')}
assert len(table)==87
names={'trimW','clearW','wideW','geomW','gBias','mBias','gPart','mPart','gFree','mFree','gBroad','mBroad','wScale'}
def method(tags):
    mode,=tags&names
    return mode
def scan(k,tags):
    assert k=='hd107692'
    v,attrs,cm=df.reduced(k,tags)
    mode=method(tags)
    sel=np.ones(len(v),bool)
    for i,(a,r) in enumerate(zip(v,attrs)):
        if r['body']!='B':continue
        t=table[r['transit_id']]
        graded=t['complete']=='1'
        if mode=='trimW' or mode=='clearW':
            sel[i]=(not graded and mode=='trimW') or (graded and float(t['abs_asym'])<3.)
        elif mode in ('geomW','wideW'):
            sel[i]=abs(float(t['shift']))>=(1500. if mode=='geomW' else 2500.)
        elif mode.endswith(('Bias','Part')) and graded:
            term=mode[0]+('_shift' if mode.endswith('Bias') else '_applied')
            a[3]+=float(t[term])
        elif mode=='wScale' and graded:
            a[4]=math.hypot(a[4],.5*float(t['med_asymmetry']))
    for j,a in enumerate(v):
        if a[9] and not sel[j-1]:a[9]=0.
    return [x for x,t in zip(v,sel) if t],[x for x,t in zip(attrs,sel) if t],cm
def wing(k,tags):
    return df.reduced(k,tags) if not (names&tags) else scan(k,tags)
ll.scans=wing
class Model(Anchored):
    def __init__(self,c,j=0):
        super().__init__(c,j)
        mode=method(self.tags)
        if not (mode.endswith('Free') or mode.endswith('Broad')):return
        assert not self.law and not self.ni
        W=np.zeros((len(self.data),4))
        term=mode[0]+'_shift'
        for i,r in enumerate(self.attrs):
            if r['body']=='A':continue
            t=table[r['transit_id']]
            if t['complete']=='1':
                # Add the inferred shift to the data for a positive
                # coefficient. Integrate a zero-mean normal coefficient.
                W[i,0]=-float(t[term])
            elif mode.endswith('Broad'):
                j0=1+list(sorted(x['transit'] for x in table.values() if x['complete']=='0')).index(t['transit'])
                W[i,j0]=4.
        self.cols=np.ascontiguousarray(np.c_[self.cols,W])
        self.extra+=4
        assert self.extra<=16
        self.xy.append(('wing',W))
        self.engine.ps_attach(self.ptr,self.extra,self.nhip,self.cols.ctypes.data)
        self.u=np.pad(self.u,(0,4));self.o=np.pad(self.o,(0,4))
        self.up=self.u.ctypes.data;self.op=self.o.ctypes.data
    def summarize(self,x,p,m,w,q):
        super().summarize(x,p,m,w,q)
        if self.xy and self.xy[-1][0]=='wing':
            x['wing_mean']=w@m[:,-4]
class Target(ar.Special,Model):pass
def verify(case,n):
    h=Model(case,3);g=Model(case,1)
    rng=np.random.default_rng(sr.seed(case,3,0,148100))
    err=[];photo=[]
    for u in rng.uniform(.15,.85,(n,h.dim)):
        v,p,o=h.get(u);d=reference(h,p)
        err.append(abs(v-d[-1]))
        assert g.dim+7==h.dim
        if case.endswith(('Free','Broad')):
            photo.append(abs(o[-4]-d[4][-4]))
    assert max(err)<3.e-6 and max(photo,default=0.)<1.e-5
    return dict(case=case,draws=n,ng=h.nGaia,pairs=sum(h.data[:,9]),error=max(err),coef_err=max(photo,default=0.))
if __name__=='__main__':
    mp.Fit=dr.Fit=Model;dr.Target=Target
    if sys.argv[1]=='check':
        tests=[verify(q,5) for q in sys.argv[2].split(',')]
        write(HERE/sys.argv[3],tests);print(len(tests),max(t['error'] for t in tests))
    else:
        df.Anchored=sr.Likelihood=Model
        assert sr.Likelihood is mp.Fit and dr.Fit is Model
        df.main()
