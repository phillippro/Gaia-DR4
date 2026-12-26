"""Build an offline calculator from the exact visit directions and held residuals."""
from envelope import *
from other_epochs import other
from preserve_geometry import models
def mimic(d,p):
    X=d[PAR[:4]].values
    Q=np.linalg.qr(X)[0]
    M=np.eye(len(X))-Q@Q.T
    par=M@d.pf.values
    A=wave(d,p)[0]
    b=np.linalg.lstsq(M@A,par,rcond=None)[0]
    z,w=b.reshape(2,2)@np.array([1.,1.j])
    pos,neg=.5*(z-1j*w),.5*(z+1j*w)
    a=abs(pos)+abs(neg)
    i=np.rad2deg(np.arccos((abs(neg)-abs(pos))/a))
    o=(90.-.5*np.rad2deg(np.angle(pos)+np.angle(neg)))%360
    u=(.5*np.rad2deg(np.angle(pos)-np.angle(neg)))%360
    check(projected(i,o,u),b/a)
    eta=np.sum((M@A@b)**2)/np.sum(par**2)
    return [float(p),590.,float(i),float(o),float(u)],float(eta)
def tolist(a):
    return np.round(np.array(a,dtype=float),13).tolist()
def build():
    d,c=get()
    Q=np.linalg.qr(d[PAR[:4]].values)[0]
    par=d.pf.values-Q@(Q.T@d.pf.values)
    sets={}
    for v in c.nuisance.unique():
        sets[v]=tolist(operator(d,v))
    tab={}
    for z in c.itertuples():
        tab[z.tag]=dict(variant=z.nuisance,ref=z.no_orbit,reported=z.reported,err=tolist(d[z.tag+'_held']))
    pref={}
    for k,q in models(d).items():
        variant=k+'_preserve'
        pref[k]=q.fraction
        sets[variant]=tolist(q.L)
        tab[variant]=dict(variant=variant,ref=q.no_orbit,reported=q.reported,err=tolist(q.response))
    reference=[385.2,590.,48.,60.,311.]
    yearly,r1=mimic(d,365.25)
    near,r2=mimic(d,385.2)
    check([r1,r2],[.999960467789468,.911872331143544])
    rows=read('witnesses')
    presets={}
    for z in rows[(rows.half_width==11.6)&(rows.K_limit<=5)].itertuples():
        key=f'{z.tag}_{int(z.alpha)}_{int(z.K_limit)}'
        presets[key]=dict(orbit=[z.period,z.alpha,z.i_deg,z.node_deg,z.u_deg],score=z.rms)
    assert len(presets)==64
    v=read('band_disks')
    check(v.days,np.arange(3100,4101)/10)
    rv=tolist(v[['cosine','sine','radius','K95']])
    rvmax=tolist(v.K95_max)
    extras={}
    cases=read('band_examples')
    for code,cat,name in [('matchRV','rv_centre','weighted_visits'),('annualFree','common','weighted_visits_freeAL')]:
        z=cases[(cases['case']==cat)&(cases.tag==name)&(cases.alpha==590)].iloc[0]
        extras[code]=dict(orbit=tolist([z.days,z.alpha,z.i_deg,z.node_deg,z.u_deg]),score=z[name],hip=z.hip_change)
    a=read('band_velocities').query("analysis=='standard' and days==365.85").iloc[0]
    offgrid=tolist(a[['cosine','sine','radius','K95']])
    for label,frame in [('0',read('band_faceon')),('5',read('band_gaia'))]:
        for z in frame[frame.tag.isin(TAGS)].itertuples():
            key=f'wide_{z.tag}_{int(z.alpha)}_{label}'
            presets[key]=dict(orbit=tolist([z.days,z.alpha,z.i_deg,z.node_deg,z.u_deg]),score=z.high)
    assert len(presets)==72
    learn=read('offset_point').query("loss_stars=='all'").set_index('method').fraction.to_dict()
    z=read('common_tracks').query("tag=='median_visits' and fit=='group' and alpha==350").iloc[0]
    assert z.result=='example'
    shared=[float(z.day),350.,float(z.i_deg),float(z.node_deg),float(z.u_deg)]
    data=dict(extras=extras,offgrid=offgrid,shared=shared,other=other(),sid=META['source_id'],plx=PLX,au=AU,east=tolist(d.east),north=tolist(d.north),yr=tolist(d.year_offset),
         transit=d.transit_id.astype(str).tolist(),group=d.group.astype(int).tolist(),fov=d.fov.astype(int).tolist(),
         row=d.row.astype(int).tolist(),X4=tolist(Q.T),pf=tolist(par),L=sets,model=tab,rv=rv,rvmax=rvmax,
         ref=reference,year=yearly,mimic=near,presets=presets,mix=learn,preserve=pref)
    s=(R/'explorer.template').read_text()
    s=s.replace('/*MISSIONS*/',(R/'mission_panel.js').read_text())
    assert s.count('/*GEOMETRY*/')==1
    html=s.replace('/*GEOMETRY*/',json.dumps(data,separators=(',',':'),allow_nan=False))
    assert all(x not in html for x in ['http://','https://','<script src=','fetch('])
    (R/'Orbit_explorer.html').write_text(html)
    print('Parallax projections',yearly,r1,near,r2)
    print(len(html),'characters in the offline orbital projection calculator.')
if __name__=='__main__':build()
