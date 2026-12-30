"""Use on-axis traces and field-selector offsets for the 2024 sequence.

The largest peak can be a distinct trace ~10 pixels below the on-axis
position. Retain the two early target frames on each night as a separate
group. Never infer the requested companion from the resulting velocity.
"""
from strips import *
from calibrate import process
def run():
    flux={'early24':[],'bright24':[]};info={k:[] for k in flux};log=[]
    for tag in ('aug22','aug23'):
        with np.load(D/(tag+'_stellar.npz')) as f:
            stars,trace=f['stars'],f['trace']
        assert len(stars)==2
        tr,sky,frames=group(tag)
        keys=list(csv.DictReader(open(D/(tag+'_geometry.csv'))))
        # Normal nod displacement measured from the first pair.
        key=tag+'nod'
        np.savez_compressed(D/(key+'.npz'),star=stars[1])
        process(key)
        if tag=='aug22':
            pitch=np.median(trace[0]-trace[1])
            assert 6.3<pitch<6.95
        # 23 Aug first trace broad and discrepant by 9 px, so use the other
        # on-axis exposure, displaced by the measured nod throw.
        # Require a separate trace near the predicted location in every frame.
        dark=[read(v)[1] for v in sky]
        background=dark.pop()
        for chip in range(3):background[chip]=np.median(np.stack([background[chip],dark[0][chip],dark[1][chip]]),axis=0)
        del dark
        for j,frame0 in enumerate(frames):
            a=next(r for r in keys if r['dp_id']==frame0)
            nod=int(float(a['fsel'])<-.15)
            template=0 if not nod and tag=='aug22' else 1
            ref=trace[template]
            offset=np.median(ref-trace[0])+(pitch if not nod and template==1 else 0.)
            group_name='early24' if j<2 else 'bright24' if j<len(frames)-4 else 'late24'
            peaks=[(float(a['y%d'%i]),float(a['flux%d'%i])) for i in range(7) if a.get('y%d'%i)]
            y0,level=min(peaks,key=lambda t:abs(t[0]-offset))
            take=(abs(y0-offset)<1.2 and level>30.)
            key=tag+('nod' if template else '')
            r=dict(dp_id=frame0,group=group_name,nod=nod,predicted=offset,actual=y0,level=level,delta=y0-offset,used=int(take),
                   calibration=key,original_peak=peaks[0][0])
            log.append(r);print(r,flush=True)
            assert take==(group_name!='late24')
            if not take:continue
            h,v=read(frame0);v-=background
            # Reference the extraction to the best stellar PSF in that nod.
            z=extract(v,ref,y0-np.median(ref-trace[0]));del v
            h.update(role='offset',dy=y0,peak=level,cal_key=key)
            info[group_name].append(h);flux[group_name].append(z)
        del background
    save('nod_selection.csv',log)
    for key,v in flux.items():
        save(key+'_info.csv',info[key])
        np.savez_compressed(D/(key+'.npz'),science=np.stack(v),fiber=fiber)
if __name__=='__main__':run()
