"""Build a self-contained viewer of matched Tau Ceti windows and 59 astrometric transits."""
from scans import *
from pixels import vec,files

def collect():
    obs=unpack('boundary')
    tau=obs[obs.sid==0].copy()
    tau['key']=tau.tid+'-'+tau.af.astype(str)
    assert len(tau)==tau.key.nunique()==444
    a=tau[tau.stable]
    b=a[a.fov==1].merge(a[a.fov==2],on=['row','af'],suffixes=('1','2'))
    b['hours']=abs(b.year2-b.year1)*365.25*24
    b['centre']=abs(b.af-5)
    b=b[b.hours<5].copy().sort_values(['centre','hours','year1'])
    img={r['transit_id']:r for r in files('case',[TAU])}
    thresh=load('threshold_levels').query('part=="all" and unit!="all"').set_index('unit').limit
    pairs=[];windows={}
    for r in b.itertuples():
        pairs.append([r.key1,r.key2,round(r.hours,5)])
    print('Matched image pairs',len(pairs),pairs[:2],flush=True)
    assert len(pairs)>0
    selected=set(b.key1)|set(b.key2)
    for u in tau[tau.key.isin(selected)].itertuples():
        x=img[u.tid]
        n=(vec(x,'n_samp_al')*vec(x,'n_samp_ac'))[1:].astype(int)
        edges=np.r_[0,n.cumsum()]
        i=int(u.af)
        I=vec(x,'af19_samples')[edges[i-1]:edges[i]].reshape(18,12)
        lim=float(thresh[str(int(10*u.row+u.af))])
        h=I>=lim
        inside=h[u.refx-5:u.refx+6,u.refz-3:u.refz+4]
        ext=h[u.refx-6:u.refx+7,u.refz-3:u.refz+4]
        al=(~inside)&(ext[:-2]|ext[2:])
        ac=(~inside)&np.pad(inside,((0,0),(1,1)))[:,:-2]
        ac[:,0:6]|=(~inside[:,:6])&inside[:,1:]
        assert al.sum()==u.extra_al and ac.sum()==u.extra_ac
        assert abs(np.max(I)-u.peak_e)<.02 and u.stable
        vals=np.round(I,2)
        assert np.array_equal(vals>=lim,h)
        windows[u.key]=dict(id=u.tid,y=round(u.year+2017.5,6),field=int(u.fov),row=int(u.row),af=int(u.af),
            I=vals.ravel().tolist(),x=int(u.refx),z=int(u.refz),cut=lim,
            al=round(float(u.al_shift),3),ac=round(float(u.ac_shift),3),
            n=int(inside.sum()),nal=int(u.extra_al),nac=int(u.extra_ac))
    assert set(windows)==selected
    obs=load('tau_track').query('method=="median"')
    score=load('tau_effect').query('method=="median"').set_index('recipe')
    sky={}
    for name,g in obs.groupby('recipe'):
        assert len(g)==59
        s=score.loc[name]
        check=np.sum(g.residual*g.projected_orbit)/np.sum(g.projected_orbit**2)
        np.testing.assert_allclose(s.scale,check,atol=1.e-7)
        sky[name]=dict(scale=s.scale,gain=s.gain,base=s.cv_base,fixed=s.cv_fixed,
            track=[[round(v.year,7),int(v.field),round(v.residual,4),round(v.projected_orbit,4),
                    int(v.group),v.transit_id] for v in g.itertuples()])
    mean=load('boundary_stars').query('sid==0').set_index('analysis').common
    return dict(pairs=pairs,windows=windows,sky=sky,summary={'al':mean['nonlinear'],'ac':mean['AC']})

def main():
    data=collect()
    text=(M/'viewer.template').read_text()
    assert text.count('@@RECORDS@@')==1
    out=text.replace('@@RECORDS@@',json.dumps(data,separators=(',',':'),allow_nan=False))
    (M/'Explore.html').write_text(out)
    print('Wrote',len(data['windows']),'windows and',len(data['sky']),'models.')
if __name__=='__main__':
    if '--test' in sys.argv:collect()
    else:main()
