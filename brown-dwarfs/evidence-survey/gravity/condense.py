"""Transmit only the calibrated stellar averages used by each recipe.
The six complex channels per wavelength and frame diagnostics suffice
for the references. Off-axis data always retain individual integrations.
"""
from astrometric import *
import parity
def check(hd,night):
    worst=0.;out=[]
    for v,(label,kw) in enumerate(variants()):
        args={k:w for k,w in kw.items() if k in ('met','flags','arc','ft','normalize','ref')}
        def reduction(use):
            os.environ['BD_REF_MEAN']=use
            return setup(hd,night,**args)
        a=reduction('never');b=reduction('always')
        assert len(a)==len(b)>0
        for q,z in zip(a,b):
            assert q['refs']==z['refs']
            for k in ('amplitude','refarg','z','valid','mjd','w'):
                assert np.array_equal(q[k],z[k],equal_nan=True)
            for k in q['refs']:
                np.testing.assert_equal(parity.averages(getdata(hd,k)),parity.star_parity(hd,night,k))
        out.append(dict(hd=hd,night=night,label=label,n=len(a),identical=1))
    p=ref_file(hd,night)
    save('verified_refs_'+night,out)
    print('all stellar calibrations match',hd,night,len(out),p.stat().st_size)
def create(hd,night):
    os.environ['BD_REF_MEAN']='never'
    stars=[int(q['ix']) for q in associations(hd,night) if q['role']=='on_axis']
    assert len(stars)>1
    by_id={i:getdata(hd,i) for i in stars}
    buf=dict(stars=stars,st=[by_id[i]['st'][:6] for i in stars],
             mjd=[np.mean(by_id[i]['mjd']) for i in stars],w=[by_id[i]['w'] for i in stars],
             parity=[parity.averages(by_id[i]) for i in stars])
    total=np.mean([np.mean(abs(archive(hd,i)['VISDATA_FT'])) for i in stars])
    for label,args in variants():
        name=ref_key(**args)
        if name in buf:continue
        fields={k:v for k,v in args.items() if k in ('met','flags','arc','normalize')}
        buf[name]=np.stack([mean_ref(getdata(hd,i,lowft=total*args.get('ft',.2),**fields)) for i in stars])
    p=ref_file(hd,night)
    np.savez_compressed(p,**buf)
    rows=parity.channels(hd,night,roles=['on_axis'],write=False)
    with p.with_suffix('.csv').open('w',newline='') as f:
        z=csv.DictWriter(f,list(rows[0]));z.writeheader();z.writerows(rows)
    print(p,p.stat().st_size,len(stars),len(rows))
if __name__=='__main__':
    for cmd in sys.argv[3:]:
        assert cmd in ('create','check')
        (create if cmd=='create' else check)(sys.argv[1],sys.argv[2])

