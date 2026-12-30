"""Matched reweighting of the alternative along-scan measurements.
Compare hypotheses on each data set separately. A change in the dimension of
the data makes the absolute change of evidence meaningless across data sets.
Within each target the arbitrary normalization cancels in every contrast.
"""
import os,sys
keys=['206893','4747','984','182488','72946','190406','13724','19467','33632','42581','174429','4113','176535','112863','206505','updated','season']
task=int(sys.argv[1]) if __name__=='__main__' else int(os.environ.get('BD_RAW_COMPARE',0))
mode=keys[task]
os.environ['BD_LINKS']='flex' if mode=='season' else ('more' if 7<=task<=14 else 'normal')
from draws import *
def altered(k):
    with np.load(D/'inputs'/'gaia'/(k+'.npz')) as z:return dict(z)
def select(i):
    k=keys[i]
    if i<6:return k,config(k),altered(k),lambda j:['main','slice','third']+(['bridge'] if i==0 else [])
    if i<15:return k,config(k),altered(k),lambda j:[('supplement' if i==6 else 'added' if i<11 else 'planet4113' if i==11 else 'shortarc')]
    import replaced
    k='206893';a=replaced.replace()
    b=dict(a);c=altered(k)
    for col in ('tg','s','c','yg','pf','H','ng','Cg','transits'):b[col]=c[col]
    return k,a,b,lambda j:[replaced.directory(k,'bracket',j)]
def evaluate(i):
    key=keys[i];k,a,b,folders=select(i)
    m=Model(k,data=a);mh=Model(k,data=b)
    rows=[]
    for j in ([1,3,4] if k=='4113' else range(5)):
        paths=list(list_results(k,j,folders(j)))
        assert len(paths)>=3,(k,j,paths)
        for rep,(path,rec) in enumerate(paths):
            h=HOSTS[j]
            with np.load(path) as f:
                sel=f['lw']>-55.
                x=f['x'][sel];lw=f['lw'][sel];lw-=logsumexp(lw)
            if rec['folder']=='bridge':
                assert rec['method']=='annealed_smc' and k=='206893'
            else:assert rec['preset']=='base' and rec['omit'] is None
            z=m.batch(x,h)[0];zn=mh.batch(x,h)[0]
            assert min(z)>-1.e80 and min(zn)>-1.e80
            err=0.
            for v,fm in [(z,m),(zn,mh)]:
                p=lw.argmax();q=m.nw+7*len(h)
                ref=fm.chi(x[p,:q],x[p,q:],h)[-1]
                if key=='season':
                    from robust import change
                    ref+=change(fm,fm.predict(x[p,:q],h)[0],x[p,q:])[0]
                err=max(err,abs(v[p]-ref))
            assert err<1.e-4,(j,err)
            delta=zn-z;w=probability(lw);wa=probability(lw+delta)
            d=logsumexp(lw+delta)
            record=dict(key=key,hd=k,j=j,rep=rep,folder=rec['folder'],seed=rec['seed'],old=m.ng,new=mh.ng,
                lnZ=rec['logz'],shift=d,orig_ess=ess(w),new_ess=ess(wa),frac=ess(wa)/ess(w),
                inter=np.minimum(w,wa).sum(),maxw=max(wa),peak=delta[wa.argmax()]-d,dense=err)
            if 'B' in h:
                l=m.nw+7*h.index('B')
                P=np.exp(x[:,l]);mass=np.exp(x[:,l+1])*x[:,13 if m.known else 7]
                record.update(p500=wa@((P>470.)&(P<540.)),p277=wa@(abs(P/277.59-1.)<.05),
                         m50=quant(mass,wa,[.5])[0],P50=quant(P,wa,[.5])[0])
            rows.append(record)
            print(k,j,rep,'ratio',round(d,4),'ess',round(ess(wa),1),'max',round(max(wa),4),flush=True)
    write('qc_'+key,rows)
if __name__=='__main__':evaluate(task)
