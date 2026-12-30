"""Raw input and time check for the last two CRIRES+ dates."""
from clocks import *
from inputs import write as save
def run():
    raw={r['dp_id']:r for r in read(D.parent/'gravity'/'gl229_raw.csv')
         if r['target']=='HD 42581 B' and r['instrument']=='CRIRES'}
    selection=read(D/'index.csv')
    first={x for r in selection if r['role']=='B' and int(r['epoch'])<7
           for x in r['input'].replace('.fits','').split()}
    out=[]
    for q in selection:
        if q['role']!='B' or int(q['epoch'])<7:continue
        names=q['input'].replace('.fits','').split()
        assert len(names)==2 and not set(names)&first
        for name in names:
            u=raw[name]
            mid=float(u['mjd_obs'])+float(u['exposure'])/172800.
            assert abs(mid-float(q['t']))<.015
            out.append(dict(epoch=q['epoch'],raw=name,product=q['product'],id=q['id'],
                    release=u['release_date'],mid=mid,length=u['exposure'],nod_mean=q['t'],
                    nominal=q['rel'],berv=q['berv']))
    assert len({r['raw'] for r in out})==len(out)==8
    assert set(raw)==first|{r['raw'] for r in out}
    for row,tdb in zip(out,bjd(np.array([r['mid'] for r in out]))):row['bjd_mjd']=tdb
    for q in set(r['product'] for r in out):
        idx=[r for r in out if r['product']==q]
        m=(np.mean([r['mid'] for r in idx])-float(idx[0]['nod_mean']))*86400.
        for r in idx:r.update(nod_delta_s=m)
    save('clock_extra',out)
    print(len(out),max(abs(x['nod_delta_s']) for x in out))
if __name__=='__main__':run()

