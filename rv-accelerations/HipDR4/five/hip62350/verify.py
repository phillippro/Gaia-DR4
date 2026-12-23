"""Check the released HIP 62350 tables. Run from this directory, optionally with --kernel."""
import argparse
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from summarize import sample, weight, quant

def read(name):
    return pd.read_csv("tables/" + name + ".csv")

def verify(kernel):
    runs,deep,locked=map(read,['runs','deep_runs','locked_runs'])
    # The first four seed blocks of the deeper ensembles also appear in runs.csv.
    merged=pd.concat([runs,deep,locked],ignore_index=True)
    assert merged.groupby('seed').model.nunique().max()==1
    unique=merged.drop_duplicates('seed')
    assert len(unique)==92 and unique.n.sum()==212000
    a=np.load('astrometry.npz')
    assert int(a['sid'])==3927604694336986368 and int(a['ng'])==69 and int(a['na'])-int(a['ng'])==72
    assert not set(a.files).intersection(['rv','vr','Z'])
    assert a['D'].shape==(146,11) and np.isclose(a['D'][-1,-1],1/50)
    assert np.allclose(a['Q'].T@a['Q'],np.eye(a['Q'].shape[1]))
    for row in read('fits').itertuples():
        g=runs[(runs.data==row.data)&(runs.model==row.model)]
        x=sample(row.data,row.model)
        assert len(x)==row.n==g.n.sum() and len(g)==4
        assert set(x.seed)==set(g.seed) and np.isfinite(x.values).all()
        if row.data!='noE':
            assert (x[['ln_rv','chi_rv','ln_S']].values==0).all()
        np.testing.assert_allclose(logsumexp(g.lnZ)-np.log(len(g)),row.lnZ,atol=2e-6)
        for key,y in [('P',x.P),('mass',x.M1*x.q*1047.3486),('a0',x.photocentre_au*x.parallax)]:
            np.testing.assert_allclose(quant(y,weight(x)),[getattr(row,key+s) for s in ('16','50','84')],rtol=1e-7)
    for row in read('deep').itertuples():
        g=deep[deep.model==row.model]
        x=sample('deep',row.model)
        assert len(x)==g.n.sum()==row.n and x.groupby('seed').rep.nunique().max()==1
        assert set(x.rep)==set(range(4)) and set(x.seed)==set(g.seed)
        np.testing.assert_allclose(logsumexp(g.lnZ)-np.log(len(g)),row.lnZ)
    for k,p in [('w7',7.331125),('w5',5.81374)]:
        x=sample('locked',k)
        assert set(x.seed)==set(locked[locked.model=='fixed'+k[-1]].seed)
        np.testing.assert_allclose(x.P,p)
    nobs=passed=designs=0
    for table in ('simulation','validation','fixed_period','all_nights','hybrid'):
        df=read(table)
        assert (df.correct<=df.top1+1e-6).all()
        assert ((df.correct+df.false_decisive)<=1+1e-6).all()
        np.testing.assert_allclose(df[['pick_w7','pick_w5','pick_double']].sum(axis=1),1,atol=1e-6)
        nobs+=df.per_class.sum()
        for _,block in df.groupby(['data','scheme','n','instr','jitter','red','season']):
            assert len(block)==3 and set(block.truth)=={'w7','w5','double'}
            passed+=int(block.correct.min()>=.90 and block.false_decisive.max()<=.05)
            designs+=1
    assert nobs==1521408 and designs==508
    nights=pd.read_csv('nights.csv')
    h=read('hybrid_dates')
    assert len(nights)==336 and nights.date.nunique()==336
    assert (nights.altitude>=35).all() and (nights.sun_alt<=-18).all()
    for _,g in h.groupby('model'):
        assert g.night.nunique()==len(g)==12 and (g.local.str[:4].value_counts()==6).all()
        assert (nights.iloc[g.night].utc.values==g.utc.values).all()
    if kernel:
        from fit import Test, sophie, velocity
        L=Test('sky','free')
        rng=np.random.default_rng(62350)
        u=rng.uniform(size=(64,8))
        b=L.physical(u)[0]
        flipped=b.copy()
        flipped[:,:,[4,5]]+=np.pi
        assert L.args[2:4]==[0,0] and (L.calc(b)[:,1]==0).all()
        np.testing.assert_allclose(L.calc(b)[:,0],L.calc(flipped)[:,0],rtol=1e-9)
        t=sophie()[0]
        assert len(t)==4 and (t+2017.5>2008).all()
        assert Test('noE','single').args[2]==26
        np.testing.assert_allclose(velocity(b,t),-velocity(flipped,t),atol=1e-7)
        u[:,7]=.05
        np.testing.assert_allclose(L(u),L.calc(b)[:,0])
        print('Astrometry-only kernel, nodal ambiguity, mass independence and RV selection verified.')
    print(len(unique),'seeds,',unique.n.sum(),'last-stage particles,',nobs,'simulation records.')
    print('Designs passing the joint threshold:',passed,'of',designs)
    print(read('trend').query("truth=='w7' and scheme=='edges' and prob>=.9").groupby('instr').n.min())

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--kernel',action='store_true')
    verify(p.parse_args().kernel)
