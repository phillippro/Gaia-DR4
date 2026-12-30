"""Condense the HD 30003 SWAP calibration into complex reference spectra.
Using these reference arrays is equivalent to evaluating Swap.reference()
at the fitted calibration coordinates in each reduction.
"""
from cd_target import *
def export(yr):
    for i in [0,1,2,3,18,22]:
        t,k=variants()[i]
        if i>0:solve(yr,t,**k)
        x=where(yr,t)
        a=observations(ids(yr,'cal'),**k)
        fields=dict(w=a[0]['w'],st=a[0]['st'][:6])
        for g in x:
            p={'whole':a,'early':a[:4],'late':a[4:]}[g]
            obj=Swap(p);phi,amp=obj.reference(x[g])
            val=amp*np.exp(1j*phi)
            fields['xy_'+g]=x[g];fields['z_'+g]=val
            fields['time_'+g]=np.mean([np.mean(o['mjd']) for o in p])
            assert np.count_nonzero(np.isfinite(val))>.70*val.size
        q=OUT/('reference_'+NIGHTS[yr]+'_'+t+'.npz')
        np.savez_compressed(q,**fields)
        with np.load(q,allow_pickle=False) as f:
            for key in fields:np.testing.assert_array_equal(f[key],fields[key])
        print(q.name,q.stat().st_size,flush=True)
if __name__=='__main__':
    for yr in sys.argv[1:]:export(int(yr))
