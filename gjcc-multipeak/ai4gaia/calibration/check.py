"""Audit counts and calculations in the included tables without re-training."""
from pathlib import Path
import numpy as np,pandas as pd,hashlib,zipfile
p=Path(__file__).resolve().parent
with zipfile.ZipFile(p/'input/observed.zip') as z:
    assert z.testzip() is None
    assert hashlib.sha256(z.read('gjcc06/v06/external/field/SB.json.gz')).hexdigest()=='0ff70c180395f23b5321ddc82d517308e14b3352edeb9e9c0179e103b4effc8d'
b=pd.read_parquet(p/'input/contrasts.parquet')
assert len(b)==194894 and b.source_id.nunique()==6243
o=pd.read_parquet(p/'input/ccd')
assert (len(o),o.nccd.sum(),o.source_id.nunique())==(100066,848039,1049)
d=pd.read_parquet(p/'ccd/pair_predictions.parquet')
assert (len(d),d.source_id.nunique(),d[d.absz>5].source_id.nunique())==(38664,1035,43)
for tag,caught in [('logit_ipd',374),('ccd_ipd',369),('scatter',340)]:
    keep=d.groupby('region')['score_'+tag].rank(method='first',ascending=False)<=np.ceil(.05*d.groupby('region').source_id.transform('size'))
    assert (keep.sum(),((d.absz>5)&keep).sum(),(d.absz>5).sum())==(1934,caught,395)
x=pd.read_csv(p/'xp/individual.csv',dtype={'region':str})
assert (len(x),x.n.sum())==(6240,503791)
m=x[['base','XP','broad']].mul(x.n,axis=0).groupby(x.region).sum().div(x.groupby('region').n.sum(),axis=0)
assert (m.XP<m.broad).sum()==12 and abs((1-m.XP.mean()/m.broad.mean())*100-.030474)<.0001
c=pd.read_csv(p/'transfer/power.csv')
c=c[(c.subset=='all')&(c.period_days==365.25)].set_index('model')
assert abs(c.loc['annual_fov_independent','mean_pct']-43.646576)<.00001
assert abs(c.loc['template_reselected','mean_pct']-99.89168)<.00001
assert pd.read_csv(p/'transfer/selection.csv').trials.sum()==799232
print('Inputs, sample sizes, pair flags, transit errors and transfer controls verified.')
