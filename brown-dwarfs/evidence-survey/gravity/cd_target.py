"""Independent GRAVITY maps for CD−35 2722 B with the swap double.
No astrometric orbit is used to set the maximum. Calibrate normal and
swapped phases first, without the science files. Early and late calibrations
are separate sensitivity tests on the same photons.
"""
from swap import *
def where(yr,label):
    if label not in ['standard','pipeline','tight','loose','no_ft','allreject']:label='standard'
    file=OUT/('cal_%s_%s.csv'%(NIGHTS[yr],label))
    r=read(file)
    xy={t['group']:location(t).astype(float) for t in r if t['rank']=='0'}
    return xy
def science(night,subset=None,ref='pair',amp='swap',position=None,label='standard',**k):
    yr=NIGHTS.index(str(night));c=ids(yr,'cal');s=ids(yr,'obj')
    if subset is not None:s=[i for i in s if i in subset]
    objects=observations(s,**k)
    reference_label=label if label in ['standard','pipeline','tight','loose','no_ft','allreject'] else 'standard'
    q=OUT/('reference_'+str(night)+'_'+reference_label+'.npz')
    use=position is None and q.exists() and amp=='swap'
    xy=where(yr,label)
    if use:
        # Avoid shipping full calibration files to another machine.
        with np.load(q,allow_pickle=False) as f:
            for t in xy:np.testing.assert_allclose(xy[t],f['xy_'+t],rtol=0.,atol=1.e-9)
            for o in objects:
                np.testing.assert_array_equal(o['w'],f['w'])
                np.testing.assert_array_equal(o['st'][:6],f['st'])
            refs={g:(f['z_'+g],float(f['time_'+g])) for g in xy}
    else:
        cal=observations(c,**k)
        assert all(np.all(a['w']==cal[0]['w']) and np.array_equal(a['st'][:6],cal[0]['st'][:6]) for a in objects)
    def reference(g):
        p={'whole':cal,'early':cal[:4],'late':cal[4:]}[g]
        sw=Swap(p)
        loc=xy[g] if position is None else np.array(position)
        phi,y=sw.reference(loc,amplitude=amp)
        return y*np.exp(1j*phi),np.mean([np.mean(a['mjd']) for a in p])
    if not use:refs={g:reference(g) for g in xy}
    out=[]
    for o in objects:
        ix=o['file']
        t=np.mean(o['mjd'])
        j=(t-refs['early'][1])/(refs['late'][1]-refs['early'][1])
        # The default uses the double across the full night in one fit.
        v=refs['whole'][0]
        if ref in ['before','after']:v=refs['early' if ref=='before' else 'late'][0]
        elif ref=='time':
            z=np.clip(j,0.,1.)
            v=(1.-z)*refs['early'][0]+z*refs['late'][0]
        elif ref=='block':v=refs['early' if ix%12<6 else 'late'][0]
        else:assert ref=='pair'
        out.append(dict(o,amplitude=abs(v),refarg=np.angle(v),refs=c,block=ix//6))
    return out
def caltest(yr):
    for v in [1,2,3,18,22]:
        label,k=variants()[v]
        solve(yr,label,**k)
if __name__=='__main__':
    import sys
    caltest(int(sys.argv[1]))
