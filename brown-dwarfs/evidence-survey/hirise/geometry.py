"""Identify separate nods and an interleaved trace in the 2024 sequence.
Use geometry, never a matched-filter velocity, to select an extraction.
"""
from strips import *
def profile(dat,trace):
    z=np.arange(-62,63);p=[]
    for h,y in enumerate(trace):
        rates=dat[h%3][np.rint(y[::7]).astype(int)+z[:,None],x[::7]]
        f=np.nanmedian(rates,axis=1)
        p.append(f-np.nanmedian(f))
    a=np.median(p,axis=0)
    peaks=find_peaks(a,distance=5,prominence=max(5.,np.nanmedian(abs(a))*4.))[0]
    peaks=sorted(peaks,key=lambda i:-a[i])
    info={}
    for j,i in enumerate(peaks[:7]):
        win=np.arange(max(0,i-3),min(len(a),i+4))
        w=np.maximum(a[win],0.)
        if sum(w)>0:info.update({'y%d'%j:(w@z[win])/sum(w),'flux%d'%j:a[i]})
    return info,a
def run(tag):
    tr,sky,science=group(tag)
    ids=[r['dp_id'] for r in csv.DictReader(open(D.parent/'gravity'/'survey_raw.csv')) if r['ob_id']=='4002955' and r['dp_id'].startswith(tr[:16])]
    assert len(ids)==len(science)+4
    with np.load(D/(tag+'.npz')) as z:
        base=z['trace']
    skyim=read(sky[1])[1]
    rows=[];results=[];stars=[];coords=[];used=[]
    for key in ids:
        row,v=read(key)
        islong=key in science
        if islong:v-=skyim
        p,y=profile(v,base)
        rows.append(dict(row,**p));results.append(y)
        print(key,' '.join('%.2f/%.1f'%(p['y%d'%j],p['flux%d'%j]) for j in range(len(p)//2)),flush=True)
        if not islong:
            # A 200 s on-axis shot may contain more than one reference.
            # Record the measured broadband profile, and only solve for a
            # trace if it has the width of a stellar PSF.
            try:
                tr0,r=traces(v)
                star=extract(v,tr0,0.)[0]
                stars.append(star);coords.append(tr0);used.append(key)
                rows[-1].update(rms50=np.median([a['rms'] for a in r]),width50=np.median([a['sigma_conv'] for a in r]),
                                median=np.median(star[:,0]),trace_id=len(stars)-1)
            except (AssertionError,ValueError,TypeError) as e:
                print('No clean trace',key,str(e)[:60],flush=True)
        del v
    save(tag+'_geometry.csv',rows)
    np.savez_compressed(D/(tag+'_stellar.npz'),tags=np.array(used),stars=np.array(stars),trace=np.array(coords),profiles=np.array(results))
if __name__=='__main__':
    for tag in sys.argv[1:]:run(tag)
