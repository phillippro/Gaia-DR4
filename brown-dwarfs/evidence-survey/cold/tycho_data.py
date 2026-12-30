"""Observed Tycho positions of bright counterparts outside Hipparcos.

Tycho and Tycho-2 measured almost the same photons. Keep these reductions
mutually exclusive. The Tycho-Gaia solution identifies the crossmatch
only and supplies no astrometric constraint.
"""
from epochs import *
F=P/'oldsky'
def cat(file):
    ret=[]
    with open(file)as f:
        for row in csv.reader(f,delimiter='\t'):
            if not row:continue
            r=[k.strip()for k in row]
            if r[0]=='_r':cols=r
            elif r[0] and r[0][0].isdigit():
                assert len(r)==len(cols)
                ret.append(dict(zip(cols,r)))
    return ret
def main():
    targets={r['key']:r for r in rd(P/'targets.csv')}
    gaia={r['source_id']:r for r in rd(I/'perspective.csv')}
    cache=rd(P/'cache.csv')
    out=[];info=[];centres={}
    for v in rd(F/'catalogues.csv'):
        path=F/v['file'];kind='T2'if '/259/'in v['url'].replace('%2F','/')else 'T1'
        if 'tgas'in path.name:kind='TGAS'
        key='w13'if path.name.startswith('t')else path.name[:3]
        src=targets[key]['a_id'];ref=gaia[src]
        q=cat(path)
        info.append(dict(key=key,source_id=src,kind=kind,**v,sha256=sha(path),n=len(q)))
        if not q:continue
        r,=q
        if kind=='TGAS':
            assert r['Source']==src and r['TYC2']=='2492-57-1'
            continue
        if key not in centres:
            refs=[]
            for file in cache:
                if src not in file['sources'].split():continue
                refs.extend((x['ra0'],x['dec0'])for x in rd(O/file['name'])if x['source_id']==src)
            [(rx,ry)]=list(set(refs));centres[key]=(float(rx),float(ry))
        rx,ry=centres[key]
        if kind=='T2':
            name='-'.join(r['TYC'+i]for i in '123')
            x,y,ex,ey,sx,sy,c=(float(r[k])for k in 'RA(ICRS) DE(ICRS) EpRA-1990 EpDE-1990 e_RAdeg e_DEdeg corr'.split())
            ex+=1990.;ey+=1990.
            pi,sp,cx,cy=('',)*4
        else:
            name='-'.join(r['TYC'].split())
            x,y,sx,sy,c=(float(r[k])for k in 'RAICRS DEICRS e_RAICRS e_DEICRS DE:RA'.split())
            pi,sp,cx,cy=(float(r[k])for k in 'Plx e_Plx Plx:RA Plx:DE'.split())
            ex=ey=1991.25
        a,d=np.radians([x,y])
        u,v,w=coords(rx,ry)@np.array([np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)])
        X=u*MAS/w;Y0=v*MAS/w
        def pos(var,epoch,project):
            return (float(ref[var])-(rx if var=='ra'else ry))*3.6e6*project+float(ref['pm'+var])*(epoch-2017.5)
        dx=X-pos('ra',ex,np.cos(np.deg2rad(ry)));dy=Y0-pos('dec',ey,1.)
        dc=np.sqrt((dx/sx)**2+(dy/sy)**2)
        out.append(dict(key=key,source_id=src,TYC=name,catalog=kind,epoch_e=ex,epoch_n=ey,ra0=rx,dec0=ry,east=X,north=Y0,
                sx=sx,sy=sy,rxy=c,pi=pi,sp=sp,rxp=cx,ryp=cy,delta_e=dx,delta_n=dy,distance=np.hypot(dx,dy),diag_norm=dc,
                VT=r['VTmag'],G=ref['phot_g_mean_mag'],z=r.get('pflag',''),code=r.get('posflg',r.get('MultFlag',''))))
        print(key,kind,name,round(dx,1),round(dy,1),round(dc,2),sx,sy,flush=True)
    assert len({x['TYC']for x in out})==len(set(x['key']for x in out))
    save(F/'points.csv',out);save(F/'sources.csv',info)
if __name__=='__main__':main()
