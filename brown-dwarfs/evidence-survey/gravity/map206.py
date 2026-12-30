"""Locate peaks in the 206893 visibility spectra without using the predicted orbit.
Inner-field maps include exploratory, offset pointings. No association is assumed.
The independence unit in the amplitude model is an independent archive product.
"""
from fringe import Score,D,groups,save
import numpy as np,csv,sys
from pathlib import Path
def pub():
    t=list(csv.DictReader(open(D.parent/'inputs'/'gravity.csv')))
    return {str(int(float(r['mjd'])))+'_'+r['body']:np.array([float(r['east']),float(r['north'])]) for r in t}
def get(k):
    with np.load(D/('hd206_'+k+'.npz')) as z:
        d=dict(z)
    center=d.pop('center')
    for field in ('d','s','d0','s0'):d[field]=d[field].astype(complex if field[0]=='d' else float)
    groups[k]=(None,None,center)
    return d
def best(m,tag,mode,X,Y,C,V,ok=None):
    p=m.peaks(mode,X,Y,C,V,ok)[:5]
    # Refine more than one alias only when scores are close.
    peak=np.array([m.refine(mode,a[:2],ok) for a in p if a[2]>=.89*p[0,2] or a[2]==p[0,2]])
    win=peak[np.argmax(peak[:,2])]
    alt=p[np.linalg.norm(p[:,:2]-win[None,:2],axis=1)>1.5]
    rival=alt[0] if len(alt) else np.array([np.nan]*3)
    return dict(field=m.key,variant=tag,mode=mode,files=len(np.unique(m.ids)),n=len(m.ids),
        east=win[0],north=win[1],score=win[2],gap=win[2]-rival[2],next_e=rival[0],next_n=rival[1])
def run(k):
    d=get(k)
    inner=k.endswith('_c');ref=pub().get(k,None)
    results=[];maps={}
    full=(2.045,2.405)
    sets=[('',4,full,'nominal'),('',3,full,'cubic'),('',6,full,'sixth'),('0',4,full,'night'),
          ('',3,(2.045,2.227),'blue'),('',3,(2.227,2.405),'red')]
    for cfg in sets:
        m=Score(k,d,cfg)
        # Preserve data-block identities even when only a subset of the
        # baselines survived in the ratios.
        block=np.cumsum(np.r_[True,(np.diff(d['bl'])<=0)|(np.diff(d['id'])!=0)])
        # A modestly broader search for the inner pointings.
        width,delta=(40.,.5) if inner else (18.,.25)
        if k=='59454_c':width=82.;delta=.65
        grid=np.arange(-width,width+.01,delta)
        X,Y=np.meshgrid(m.cx+grid,m.cy+grid)
        m.shape=X.shape;X=X.ravel();Y=Y.ravel()
        C,V=m.interpolate(X,Y)
        for mode in (['file','epoch','phase','delay'] if m.tag=='nominal' else ['file']):
            r=best(m,m.tag,mode,X,Y,C,V)
            if ref is not None:
                r.update(ref_e=ref[0],ref_n=ref[1],distance=np.linalg.norm(ref-[r['east'],r['north']]),at_ref=m.score(mode,*m.raw(ref)))
            if m.tag=='nominal' and mode=='file':
                for lab,z in [('file',d['id']),('block',block),('baseline',d['bl'])]:
                    choices=np.unique(z)
                    if len(choices)<2:continue
                    pos=np.array([m.peaks(mode,X,Y,C,V,z!=s)[0,:2] for s in choices])
                    dist=np.linalg.norm(pos-[r['east'],r['north']],axis=1)
                    r[lab+'_n']=len(pos);r[lab+'_max']=dist.max();r[lab+'_within1']=(dist<1.).mean()
                if len(np.unique(block))>=2:
                    for v in (0,1):
                        p=best(m,'alternate'+str(v),mode,X,Y,C,V,block%2==v)
                        results.append(p)
                if k in ('60127_B','60127_c','60834_c','60834_B','59454_c','60465_c'):
                    maps['x']=X.reshape(m.shape)[0,::2];maps['y']=Y.reshape(m.shape)[::2,0]
                    maps['score']=m.score('file',C,V).reshape(m.shape)[::2,::2]
            r['mjd']=np.mean(d['t']);results.append(r)
            print(k,r['variant'],mode,round(r['east'],3),round(r['north'],3),round(r['score'],2),flush=True)
        del C,V
    if maps:np.savez_compressed(D/('map206_'+k+'.npz'),**maps)
    save('locate206_'+k,results)
if __name__=='__main__':run(sys.argv[int(sys.argv[1])+2])
