"""Reconstruct low-dimensional, measurable signatures for the surface experiments."""
from strip_insert import *
from functools import lru_cache
from scipy.linalg import helmert
TAGS=['base']+[pre+r[0]for r in list(cases())[1:]for pre in ['p','n']]
COLS=['rigid']+co.KEYS
def masks():
    return [('full',()),('red',(10,13,14,16,17,19,20)),('blue',(0,1,2,3,4,5,7,8)),
            ('noblue',(19,20)),('nored',(0,1,2)),('wide',())]+[('del%d'%h,(h,))for h in eligible()]
def work(part):
    lab,omit=masks()[part];scale=1. if lab=='wide'else .55
    sub=not part
    measures=[];curves=[];dense=[]
    for tag in TAGS:
        if part>=6 and tag not in ['base','pmove','nmove','pgray','ngray','pthermal','nthermal']:continue
        r=cm.pack(tag,omit,scale,BASE)
        y=np.vstack((r['rigid'],r['y'].reshape(len(co.KEYS),r['n'])))@r['Q']
        t=r['t']
        g=cl.template(t)[:,0];g-=g.mean()
        Q=r['Q']
        assert np.max(abs(y.mean(1)))<1.e-6
        if tag=='base':
            b=cm.pack('base',omit,scale)
            for key in ('rigid','C','y'):np.testing.assert_allclose(r[key],b[key],rtol=.000001,atol=.0001)
        v=cm.analyze(r)
        meta=dict(mask=lab,omitted=' '.join(map(str,omit)),cal=scale,tag=tag,check=r['identity'])
        h=g/(g@g)
        measures.append(dict(**meta,**dict(zip(COLS,y@h)),**{k+'_gls':v[k]for k in co.KEYS[1:4]},
                  **{k+'_free':v[k+'_free']for k in co.KEYS}))
        for j,u in enumerate(t):
            curves.append(dict(**meta,bjd=u,demeaned=g[j],**dict(zip(COLS,y[:,j]))))
        if tag=='base':
            # Project arbitrary nightly deviations orthogonal to the clock.
            B=np.kron(np.eye(len(co.KEYS)),Q@h)
            V=B@r['C']@B.T
            a=B@r['y'];assert max(abs(a-y[1:]@h))<1.e-6
            for j,key in enumerate(co.KEYS):
                dense.append(dict(**meta,column=key,**dict(zip(co.KEYS,V[j]))))
        print(lab,tag,*np.round(y@h,4),flush=True)
    for key,L in [('vector',measures),('series',curves),('covariance',dense)]:
        bg.save(BASE/f'{key}_{part:02d}.csv',L)
if __name__=='__main__':work(int(sys.argv[1]))
