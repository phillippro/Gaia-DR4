"""Replay main estimates from the public summary tables without the individual trials."""
import population as pp
import numpy as np

def replay():
    pp.hosts=pp.read('windows.csv').set_index('name')
    w=pp.hosts
    assert w.index.is_unique and w.hip.is_unique and w.source_id.is_unique
    assert w[['nr','ng','nh']].sum().tolist()==[84375,36501,51185]
    assert w.filter(regex=r'^det[0-9]').sum().sum()==58
    assert (w.cat>0).sum()==52 and w.cat.sum()==61
    out=pp.read('estimates.csv').set_index('case')
    a=pp.read('memberships.csv').set_index('name').loc[w.index]
    z=a['p0 pA pB pAB'.split()].to_numpy()
    r=pp.read('responses.csv').set_index('name').loc[w.index]
    c=r[[i+'_given_'+j for i in pp.names for j in pp.names]].to_numpy().reshape(-1,4,4)
    assert np.all(z>=0) and np.all(c>=0)
    np.testing.assert_allclose(c.sum(axis=1),1)
    np.testing.assert_allclose(z.sum(axis=1),1)
    assert (a.pAB>.5).sum()==3 and (a.pB+a.pAB>.5).sum()==7
    for lab,mask,prior in [('baseline',None,'flat'),('solar_mass',w.M.between(.9,1.1).values,'flat'),('skeptical',None,'skeptical')]:
        t=pp.infer('replay',c,z,mask=mask,prior=prior)
        keys=['R_025','R_50','R_975','gap_50','A_given_B_50','A_without_B_50','Pr_enhance']
        np.testing.assert_allclose([t[k] for k in keys],out.loc[lab,keys].to_numpy(float),rtol=1e-5)
        print(lab, 'R: %.3f [%.3f, %.3f], P(no A | B) %.3f'%(t['R_50'],t['R_025'],t['R_975'],t['gap_50']))
    tw=w.M.between(.9,1.1)&w.feh.abs().le(.1)
    print('Solar mass and metallicity, N =',tw.sum(),'weighted A, B, AB:',z[tw,1:].sum(axis=0))
    assert tw.sum()==80 and z[tw,3].sum()==0
    f=pp.read('solar.csv').set_index('name').loc[w.index]
    assert np.all(f[['neither','J','S','both']].sum(axis=1)==f.n)
    assert f.n.sum()==188160 and f.both.sum()==253
    rtab=pp.read('recovery.csv')
    assert rtab[rtab.method=='recovered'].n.sum()==1128960
    assert np.all(rtab[['neither','first','second','both']].sum(axis=1)==rtab.n)
    mock=pp.read('mock_surveys.csv')
    null=mock[mock.true_R==1]
    print('Mock surveys with null truth and median >= observed:',(null['median']>=out.loc['baseline','R_50']).sum(),'of',len(null))
    assert (null['median']>=out.loc['baseline','R_50']).sum()==53
    print('All replay checks passed.')
if __name__=='__main__': replay()
