"""Evidence ratios for the strictly held seasons in profile_reserve.py."""
from pathlib import Path
import numpy as np,sys
import profile_orbit as po
from unittest.mock import patch
D=po.H
full=np.load(D/'fit_d50_s075.npz')
T,t=full['T'],full['time']
def choices(fold):
    for base in ['learn','reserved']:
        for kind,width in [('fixed',0.),('joint',.7)]:
            yield base+str(fold)+'-'+kind,(base+str(fold),width,width)
def tables(name):
    z=np.load(D/('fit_'+name+'.npz'))
    I=np.searchsorted(T,z['T']);assert np.array_equal(T[I],z['T'])
    u=len(I)-1
    np.testing.assert_allclose(t[I],z['time'],rtol=0.,atol=.000001)
    q=np.zeros((u,len(t)));q[:,I]=z['Q']
    assert np.max(abs(q.sum(axis=1)))<1.e-9
    return t,u,z['v'].reshape(3,u),z['C'],q
def install():
    for i in (1,2,3):
        for key,s in choices(i):
            po.cases[key]=s
            if key.startswith('learn'):po.hold[s[0]]=po.hold['s'+str(i)]
            expect=~np.isin(T,po.hold.get(s[0],()))
            with np.load(D/('fit_'+s[0]+'.npz')) as a:
                assert np.array_equal(T[expect],a['T'])
    po.tables=tables
def check():
    save=po.bg.save
    def written(path,tab):
        assert path.stem=='check_folds'
        save(D/'check_reserved.csv',tab)
    with patch.object(po.bg,'save',written):
        po.validate(4,[key for i in [1,2,3] for key,s in choices(i)])
if __name__=='__main__':
    install()
    if sys.argv[1]=='check':check()
    else:
        k,j=divmod(int(sys.argv[1]),len(po.laws))
        rep,i=divmod(k,3)
        for opt,s in choices(i+1):
            for model in range(4):po.trial(opt,po.laws[j],model,rep,int(sys.argv[2]))

