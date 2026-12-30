"""Independent polarization and reference checks on HD 984, MJD 60991.

There is no trailing star in either original OB. Use the next star in the
following block as a cross-block check of the first five integrations.
Analyze the preceding star separately in each block. Never use one polarization
or one reduction to select the peak in another. This is a diagnostic only.
"""
import os,sys
from unittest.mock import patch
from pathlib import Path
import numpy as np
import astrometric as uv
from astrometric import Surface,location,norm
def forecast():
    sys.path.insert(0,str(uv.ROOT.parent/'scripts'))
    os.environ['BD_LINKS']='surface'
    import map_fit as fit
    import draws
    tag='h984early';mode='adapt';hd='984'
    out=[]
    epoch=60991.13176374572
    for j,h in enumerate(draws.HOSTS[:5]):
        for rep,(p,w) in enumerate(draws.list_results(hd,j,[fit.folder(tag,mode)])):
            assert int(w['task'])==5*rep+j
            with np.load(p) as z:
                ix=z['lw']>-50.
                X=z['x'][ix];wt=draws.probability(z['lw'][ix])
            m=draws.Model(hd,data=fit.config_map(tag,mode,rep%3))
            assert max(m.d['ti'])<epoch
            if rep==0:draws.check(m,X,h)
            y=draws.predict(m,X,h,np.array([epoch]))[0][:,0,:2]
            radius=norm(y-np.array([82.32,213.373]),axis=1)
            r=dict(hd=hd,night=60991,j=j,host=h,rep=rep,seed=w['seed'],epoch=epoch,points=len(X),max_im=max(m.d['ti']))
            for label,v in zip(('E','N','off'),(y[:,0],y[:,1],radius)):
                for name,a in zip(('025','16','50','84','975'),draws.quant(v,wt)):r[label+name]=a
            print(r,flush=True);out.append(r)
    assert len(out)==15
    uv.save('split984_prediction',out)
def data(pol,selection,met):
    first=range(16,21);second=range(22,26)
    choices={'pair':(first,(15,21)),'time':(first,(15,21)),
             'left':(first,(15,)),'right':(first,(21,)),'later':(second,(21,))}
    off,stars=choices[selection]
    get=uv.archive
    def polarized(h,i):
        z=get(h,i)
        if pol==11:return z
        return {k[4:]:v for k,v in z.items() if k.startswith('p12_')}
    def group(ind):
        level=.2*np.mean([np.mean(abs(polarized('984',j)['VISDATA_FT'])) for j in ind])
        with patch.object(uv,'archive',new=polarized):
            return {j:uv.getdata('984',j,met,255 if met=='pipeline' else 19,5.,level,True) for j in ind}
    d=group(stars);o=group(off);a=[]
    for i,t in o.items():
        dt=np.array([np.mean(d[j]['mjd'])-np.mean(t['mjd']) for j in stars])
        if len(stars)==2:assert dt[0]<0.<dt[1]
        if selection=='time':w=np.abs(dt[::-1])/np.ptp(dt)
        else:w=np.ones(len(stars))/len(stars)
        for j in stars:
            assert np.array_equal(d[j]['st'][:6],t['st'][:6]) and np.array_equal(d[j]['w'],t['w'])
        base=np.stack([uv.mean_ref(d[j]) for j in stars])
        mean=np.einsum('i,ijk->jk',w,base)
        amp=np.einsum('i,ijk->jk',w,abs(base))
        assert abs(w.sum()-1.)<1.e-9
        a.append(dict(t,amplitude=amp,refarg=np.angle(mean),refs=stars,block=0 if i<21 else 1))
    return a
def run(it):
    plan=[('pair','flux'),('time','flux'),('left','flux'),('right','flux'),('later','flux'),
          ('pair','pipeline'),('later','pipeline'),('left','pipeline')]
    j,k=divmod(it,2);pol=k+11;setting,met=plan[j]
    q=data(pol,setting,met)
    r=uv.rows(q)
    center=np.mean([t['pos'] for t in q],axis=0)
    assert norm(center-np.array([82.32,213.373]))<.1
    s=Surface(r,center,radius=79.,ds=.22)
    e,f=s.check();assert e<.25 and f<5.e-4,(e,f)
    print('configuration',pol,setting,met,len(s.r),len(s.labels),s.total,e,f,flush=True)
    masks={'all':None}
    if setting in ['pair','later'] and met=='flux':
        masks.update({t:v for t,v in uv.cuts(s).items() if t.startswith(('drop_f','even','odd','omit_t','early','late'))})
    grid,maps=s.grid(.35,masks)
    pred=uv.read(uv.OUT/'split984_prediction.csv')
    fb=[q for q in pred if q['host']=='']
    P=np.median(np.array([[float(q['E50']),float(q['N50'])] for q in fb]),axis=0)
    assert len(fb)==3 and max(abs(P-center))+6.<s.radius
    dof=2*sum(t.n-t.Q.shape[1]//2 for t in s.r)-len(s.labels)-2
    width=max(1.,s.total/dof)
    X,Y=np.meshgrid(grid+center[0],grid+center[1])
    at2=(X-P[0])**2+(Y-P[1])**2<4.
    local=maps['all'][at2]
    # The two spectra view the same atmosphere and schedule.
    # Use comparisons of peaks and ranks only, no product of evidences.
    np.savez_compressed(uv.OUT/f'split984_map_{it:02d}.npz',axis=grid,center=center,sky=maps['all'],
                        opposite=maps['negative'],pred=P,sigma2=width)
    records=[]
    for key,m in maps.items():
        peaks=s.top(grid,m,number=8 if key=='all' else 2,weights=masks.get(key),sign=-1. if key=='negative' else 1.)
        if not peaks:continue
        for z,a in enumerate(peaks):
            info=dict(variant=setting,met=met,pol=pol,test=key,files=len(s.labels),nrow=len(r),
                      E=center[0],N=center[1],lag_first=s.stamps.min(),lag_last=s.stamps.max(),
                      gap=peaks[0]['gain']-peaks[1]['gain'] if len(peaks)>1 else np.nan,
                      interp=e,interp_rel=f,off=norm(location(a)-center),**a)
            if key=='all' and z==0:
                exact=s.exact(location(a));info['error']=abs(exact-a['gain'])
                assert info['error']<.4,(info,exact)
                at=s.exact(P);high=s.local(P,margin=1.5)
                info.update(pred_E=P[0],pred_N=P[1],distance=norm(location(a)-P),pred_gain=at,
                         local_gain=high['gain'],local_E=high['east'],local_N=high['north'],
                         share_above=np.mean(m>=at),best_within2=max(local),
                         local_exceed=np.mean(m>=max(local)),sigma2=width,
                         negative_best=np.max(maps['negative']),neg_exceed=np.mean(maps['negative']>=at))
                print('best',info,flush=True)
            records.append(info)
    uv.save('split984_trial_%02d'%it,records)
def compare():
    r=[];s=[]
    for j in range(16):
        table=uv.read(uv.OUT/('split984_trial_%02d.csv'%j))
        idx={a['test']:a for a in table if a['rank']=='1'}
        head=idx['all'];u=location_float(head)
        diff=[norm(location_float(x)-u) for tag,x in idx.items() if tag.startswith('drop_f')]
        a=dict(head)
        if diff:
            a.update(omit_max=max(diff),parity=norm(location_float(idx['even'])-location_float(idx['odd'])),
               halves=norm(location_float(idx['early'])-location_float(idx['late'])))
        r.append(a)
        if j%2==0:continue
        with np.load(uv.OUT/f'split984_map_{j:02d}.npz') as f,np.load(uv.OUT/f'split984_map_{j-1:02d}.npz') as b:
            for k in ('center','axis','pred'):np.testing.assert_allclose(f[k],b[k])
            x,y=[f['axis']+c for c in f['center']]
            X,Y=np.meshgrid(x,y);P=f['pred'];radius=np.hypot(X-P[0],Y-P[1])
            sky=.5*(f['sky']/float(f['sigma2'])+b['sky']/float(b['sigma2']))
            neg=.5*(f['opposite']/float(f['sigma2'])+b['opposite']/float(b['sigma2']))
            I=np.unravel_index(np.argmax(sky),sky.shape)
            at=sky[radius==radius.min()].mean()
            delta=norm(location_float(r[-2])-u)
            c=dict(case=j//2,variant=head['variant'],met=head['met'],separation=delta,
                mean_E=X[I],mean_N=Y[I],distance=radius[I],best=sky[I],at_pred=at,within2=sky[radius<2].max(),
                larger=np.mean(sky>=at),larger_near=np.mean(sky>=sky[radius<2].max()),opp_max=neg.max(),
                pol12_at11=f['sky'].flat[b['sky'].argmax()]/f['sky'].max(),
                pol11_at12=b['sky'].flat[f['sky'].argmax()]/b['sky'].max())
            print(c,flush=True);s.append(c)
    uv.save('split984_controls',r);uv.save('split984_comparison',s)
def location_float(r):return np.array([float(r[k]) for k in ('east','north')])
if __name__=='__main__':
    if sys.argv[1]=='predict':forecast()
    elif sys.argv[1]=='compare':compare()
    else:run(int(os.environ['SLURM_ARRAY_TASK_ID']))
