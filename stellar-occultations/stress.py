"""Offline load test: one million synthetic transits, sparse matches."""
import survey as m,sys,numpy as np,pandas as pd,tempfile
from pathlib import Path
def tap(q,up=None):
    if 'sso_source' in q:
        start=int(q.split('source_id>')[1].split()[0])+1
        return pd.DataFrame(dict(source_id=start+np.arange(100),number_mp=start+np.arange(100)+1))
    if 'sso_observation' in q:
        start=int(q.split(' IN (')[1].split(',')[0])
        n=np.arange(90000)
        t=(n%9-4)*4.85
        return pd.DataFrame(dict(source_id=start+n//900,transit_id=start*100+n//9,observation_id=start*900+n,epoch=2500+n//9%100+t/86400,ra=10+t*10/3.6e6,dec=0,x_gaia=1,y_gaia=0,z_gaia=0,g_mag=17.5,ra_error_random=1,dec_error_random=1,ra_error_systematic=1,dec_error_systematic=1))
    assert len(up)==10000
    return pd.DataFrame([[0,123456789012345678,10.,0.,2016.,0.,0.,1.,1.,1.,1.,1.,1.,15.]],columns=['idx']+m.ST)
with tempfile.TemporaryDirectory() as tmp:
    m.tap=tap
    sys.argv=['survey.py','survey',tmp]
    m.main()
    assert len(m.read(Path(tmp)/'rank.csv'))==100
print('PASS')
