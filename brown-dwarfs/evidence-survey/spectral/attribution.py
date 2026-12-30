"""Measure the contribution of the two absolute tracks and relative imaging,
conditional on the same orbital velocities of B and any additional planet of A.
The two removal masks implement an exact likelihood calculation with the sky
term of B missing in just that channel. The latent cube and proposal Jacobian
are held in common, letting the wide orbit adjust to each sky displacement.
The A transfer is a sky-only attribution test with B velocities left fitted.
A real A-only planet is evaluated separately in the full evidence analysis.
"""
from pair_fit import *
assert os.environ['CD_MASKS']=='1' and general
masks={'linked':0,'no_scans':64,'no_images':128,'no_sky':192,'move_A':256}
directives=['main','broad','annual','long','noRVS','astro','BERV','seasons','astfocus','locked']
def verify(cat):
    rng=np.random.default_rng(41659);out=[]
    for law in ('main','long','annual','astro'):
        for key,opt in masks.items():
            for j in (2,3):
                p=Both('first_loose',j,cat,law)
                p.flag=j|opt|fc.define(law);errs=[]
                for i in range(4000):
                    x=p.transform(rng.random(p.dim))
                    v,y=p.call(x)
                    if v<-1.e80:continue
                    a=dict(zip(p.labels,y));b,r=slow(p,x)
                    err=max(abs(v-r),max(abs(a[k]-q) for k,q in b.items()))
                    assert err<1.e-5,(opt,j,v,r,err)
                    errs.append(err)
                    if len(errs)>=6:break
                assert len(errs)==6
                out.append(dict(input=cat,law=law,mode=key,model=j,n=len(errs),max=max(errs)))
    save('attrib_checks_'+cat+'.csv',out)
    print(len(out),max(r['max'] for r in out),flush=True)
def calc(cat,law,idx):
    tag='two_%s_%s_%03d'%(cat,law,idx)
    with np.load(F/(tag+'.npz')) as d:
        w=d['w'];x=d['x'];y=d['y'];name=str(d['case']);Z=float(d['logz'])
        j=int(d['model']);rep=int(d['rep']);labels=list(d['fields'])
    assert j>=2 and idx%4==j
    p=Both(name,j,cat,law)
    assert labels==p.labels and p.flag==fc.define(law)|j
    # Same samples as in the stored run, including any conditional columns.
    for i in np.argsort(-w)[:3]:
        np.testing.assert_allclose(p.call(x[i])[1],y[i],rtol=1.e-9,atol=1.e-5)
    res=[]
    for label,opt in masks.items():
        p.flag=j|opt|fc.define(law)
        l=np.array([p.ll(u) for u in x])
        if not opt:base=l
        d=l-base
        shift=logsumexp(np.log(w)+d);q=np.exp(np.log(w)+d-shift)
        assert np.isclose(q.sum(),1.)
        row=dict(input=cat,case=name,law=law,model=j,rep=rep,mask=label,lnZ=Z,shift=shift,
                 corrected=Z+shift,ess=1./(q@q),maxweight=max(q),overlap=np.minimum(q,w).sum(),
                 accepted=q@np.isfinite(l),n=len(w))
        for k in ('ms','alphaB','Pb','ciB','Kb'):
            for name0,v in zip(('16','50','84'),quant(y[:,labels.index(k)],q)):row[k+name0]=v
        res.append(row)
    save('attrib_%s_%s_%03d.csv'%(cat,law,idx),res)
    print(tag,name,[round(r['shift'],3) for r in res],[int(r['ess']) for r in res],flush=True)
def test(cat,law,task):
    for j in [2,3]:calc(cat,law,task*4+j)
if __name__=='__main__':
    if sys.argv[1]=='test':verify(sys.argv[2])
    else:test(sys.argv[1],sys.argv[2],int(sys.argv[3]))
