"""Copy only the inputs needed for the Hipparcos and ground RV extensions.

Read the local merged files but use the disc residuals, catalogue and a
separate Java export to reconstruct abscissae. No catalogue likelihood is
added. Keep reductions of the same spectra mutually exclusive.
"""
import hashlib,json,zipfile
from pathlib import Path
import analysis as a
from analysis import ll,read,write,HERE,I,np,math,sys
from scipy.optimize import linear_sum_assignment
from ancillary import matrix,cat,frame,inp
X=HERE/'ancillary'
KEYS={'g239':71898,'hd107692':60370,'bcir':74824,'hd37216':26653,'v478':93926}
files=[]
def sha(f):
    h=hashlib.sha256()
    with open(f,'rb') as stream:
        for block in iter(lambda:stream.read(1<<20),b''):h.update(block)
    return h.hexdigest()
def note(f,src=None):
    files.append(dict(name=str(f.name),size=f.stat().st_size,sha=sha(f),source=src or str(f.relative_to(inp.parents[2]))))
    return f
def VizieR(path,target):
    p=note(X/path,'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source='+target)
    return [s.split() for s in p.read_text().splitlines() if s.strip() and (s.strip()[0].isdigit() or s.startswith('HIP071898'))]
def velocities():
    measurements=[];stats=[];links=[]
    cuts=2453225.
    for key,name,inst in [('hd107692','HD107692','AAT'),('g239','HIP71898','KECK'),('hd37216','HD37216','KECK')]:
        v=note(inp/name/(name+'_'+inst+'.vels'))
        assert v.read_text().startswith('BJD RV eRV')
        y=np.loadtxt(v,skiprows=1,usecols=(0,1,2));t,x,e=y.T
        assert (e>0.).all() and (np.diff(t)>0.).all()
        if inst=='KECK':
            f=note(inp/name/(name+'_activity_HIRES_Teklu2025.tsv'))
            q=np.genfromtxt(f,skip_header=1,delimiter='\t',usecols=(0,7,8,9,10))
            te,r0,s0,c,ec=q.T
            np.testing.assert_allclose(t,te,rtol=0.,atol=1.e-5)
            np.testing.assert_allclose(x,r0-c,atol=.006,rtol=0.)
            np.testing.assert_allclose(e,np.hypot(s0,ec),atol=.006,rtol=0.)
            if key=='g239':
                L=VizieR('cls_g239.tsv','J/ApJS/255/8/table6&CPS=hip71898&-out.max=800')
                assert len(L)==len(t)==42 and all(l[1]=='hip71898' for l in L)
                z=np.array([list(map(float,l[4:7])) for l in L])
                d=abs(t[:,None]-z[:,0])
                # Cap large mismatches to avoid sacrificing any of the
                # real close pairs for a smaller total time discrepancy.
                i,j=linear_sum_assignment(np.where(d<.01,d,1.))
                shared=d[i,j]<.01
                assert shared.sum()==41 and len(set(j))==len(j)
                live=set(i[shared])
                for s,b,ok in zip(i,j,shared):
                    cls=L[b]
                    assert (z[b,0]<cuts)==(cls[2]=='k')
                    links.append(dict(i=s,j=b,obs=cls[3],jd=t[s],cls_jd=z[b,0],delta_d=d[s,b],
                                       rv=x[s],cls_rv=z[b,1],delta_ms=x[s]-z[b,1],paired=int(ok)))
                    measurements.append(dict(key=key,site='K1' if z[b,0]<cuts else 'K2',origin='CLS',
                        t=z[b,0],v=z[b,1],s=z[b,2],common=int(ok),obs=cls[3]))
            else:live=set()
            S=np.loadtxt(v,skiprows=1,usecols=(3,4))
        else:
            f=note(inp.parent/'AAT'/(name+'_AAT.vels'))
            np.testing.assert_allclose(y,np.loadtxt(f)[:,:3],rtol=0.,atol=1.e-7)
            live=set()
        for n,(t0,x0,e0) in enumerate(y):
            k='AAT' if inst=='AAT' else ('K1' if t0<cuts else 'K2')
            row=dict(key=key,site=k,origin='AAT' if inst=='AAT' else 'HIRES',t=t0,v=x0,s=e0,common=int(n in live),obs=n)
            if inst=='KECK':row.update(index=S[n,0],ha=S[n,1],uncorrected=r0[n],uncerr=s0[n],corr=c[n],corr_err=ec[n])
            measurements.append(row)
    # Public standard-star catalogue. Dates are integer JD only, and the
    # mask changes. Do not mix the two ELODIE spectra into these zero points.
    s=VizieR('ohp/g239.tsv','J/A%2BA/616/A7/rvstdmes&ID=HIP071898&-out.max=500')
    g=s[:];s=[r for r in s if r[1]=='S']
    assert len(g)==39 and len(s)==37
    local=[v.split() for v in note(inp/'sophie1.dat').read_text().splitlines() if v.startswith('HIP071898 ') and v.split()[1]=='S']
    assert s==local
    t,x,e=np.loadtxt(note(inp/'HIP71898'/'HIP71898_SOPHIE.dat'),skiprows=1).T
    assert len(t)==37
    for n,u in enumerate(s):
        name,typ,jd,value,err,mask,seq=u
        assert int(jd)+2400000==t[n]
        site='S4' if mask=='M4' else ('S5a' if t[n]<2455730 else 'S5b')
        measurements.append(dict(key='g239',site=site,origin='SOPHIE',t=int(t[n]),v=1000.*float(value),s=1000*float(err),
                               common=0,obs=seq,local=x[n],local_err=e[n],mask=mask))
    for u in sorted(set((m['key'],m['origin'],m['site']) for m in measurements)):
        key,orig,site=u
        r=[m for m in measurements if (m['key'],m['origin'],m['site'])==u]
        t,v,s=np.array([[q[k] for q in r] for k in ['t','v','s']])
        stats.append(dict(key=key,origin=orig,site=site,n=len(t),nights=len(set(np.floor(t))),
               start=min(t),end=max(t),mean=np.mean(v),rms=np.std(v),sigma=np.median(s),
               slope=np.polyfit((t-np.mean(t))/ll.Y,v,1)[0]))
    write(X/'hires_matches.csv',links);write(X/'rv_counts.csv',stats);write(I/'optical.csv',measurements)
    print(len(measurements),'RV entries incl alternatives,',sum(q['paired'] for q in links),'matched')
def normal(v):
    t=v[:,1];X=np.c_[v[:,3:5],v[:,2],v[:,3:5]*t[:,None]]/v[:,6,None]
    e=v[:,5]/v[:,6];q=np.linalg.qr(X)[0].T@e
    return float(np.linalg.norm(q))
def dvd(hip,row):
    src=note(inp/'hip2'/('H%03d'%(hip//1000))/('HIP%06d.d'%hip))
    m=np.loadtxt(src,skiprows=1)
    assert len(m)==int(row[14]) and int(row[1])==5 and int(src.read_text().split()[0])==hip
    test=np.array([normal(np.delete(m,i,axis=0)) for i in range(len(m))])
    err=normal(m);used=m[:,6]>0.
    i=test.argmin()
    if err>.1:
        assert test.min()<.02 and np.sort(test)[1]>.1
        used[i]=False
    assert normal(m[used])<.02
    return m,used,np.array(list(map(float,row[4:9]))),np.sort(test)[1]
def read_java(hip):
    f=note(X/'hip'/('H%06d.d'%hip),'ESA 2014 Java export, see ancillary/hip/source.txt')
    a=f.read_text().splitlines()
    row=a[6].lstrip('#').split();head=a[8].lstrip('#').split()
    v=np.loadtxt(f);use=v[:,6]>0
    assert int(row[0])==hip and int(row[4])==5 and int(row[2])==int(head[3])==len(v)
    assert (~use).sum()==int(head[4])
    ast=np.array(a[10].lstrip('#').split()[:5],float)
    ast[:2]=np.deg2rad(ast[:2])
    return v,use,ast
def hipparcos():
    ref=json.loads(note(frame).read_text())
    with note(cat).open() as f:
        next(f);ident={int(s[0]):s for s in map(str.split,f) if s and int(s[0]) in KEYS.values()}
    history=[];scans=[];rejected=[]
    for key,num in KEYS.items():
        sid=ll.SYSTEMS[key]['a_id'];ga=a.CATA[sid]
        x,y=np.deg2rad(ll.qrow(ga,'ra','dec'))
        T=matrix(x,y);B=np.array([T[1],-T[0]])
        mu=np.array(ll.qrow(ga,'pmra','pmdec'))
        field='bright' if float(ga['phot_g_mean_mag'])<6 else 'mid'
        md,ud,ad,second=dvd(num,ident[num])
        m,u,ast=read_java(num)
        # Check rejected scans by orbit, date and orientation rather
        # than row number. Ties sort differently on the disc.
        assert (~u).sum()==(~ud).sum()
        for j in np.where(~u)[0]:
            good=(abs(md[:,1]-m[j,1])<.001)&(md[:,0]==m[j,0])&(~ud)
            assert good.sum()==1
            k=int(np.where(good)[0][0])
            assert max(abs(md[k,3:5]-m[j,3:5]))<=.001
            rejected.append(dict(key=key,hip=num,orbit=int(m[j,0]),java_row=j,dvd_row=k,
                epoch=m[j,1],residual=m[j,5],sigma_signed=m[j,6],dvd_residual=md[k,5],dvd_sigma=md[k,6],
                n_dvd=normal(md),n_after=normal(md[ud]),next=second))
        for version,v,ok,sol in [('java',m,u,ast),('dvd',md,ud,ad)]:
            r,d,par,pe,pn=sol
            G=T@matrix(r,d).T
            offset=G[:2,2]/G[2,2]*(3.6e6*180/math.pi)
            sep=np.linalg.norm(offset+26.25*mu)
            assert sep<(100 if key=='g239' else 14)
            orb,dt,pf,U,V,res,s=v.T
            east,north=G[:2,:2]@np.array([U,V])
            z=res+pf*par+dt*(pe*U+pn*V)+offset[0]*east+offset[1]*north
            def adjust(label):
                sigma=ref[label];H=B@sigma['orientation_mas'];J=B@sigma['spin_masyr']
                return z-(east*(H[0]+J[0]*dt)+north*(H[1]+J[1]*dt)+pf*sigma['plx_offset'])
            glob=adjust('all');yy=adjust(field)
            history.append(dict(key=key,hip=num,sid=sid,version=version,n=len(v),used=sum(ok),
                  initial=normal(v),check=normal(v[ok]),group=field,parallax=par,pmra=pe,pmdec=pn,
                  east=offset[0],north=offset[1],sep=sep))
            print(key,version,len(v),sum(ok),normal(v[ok]),sep)
            for k in range(len(v)):
                scans.append(dict(key=key,hip=num,version=version,accepted=int(ok[k]),record=k,
                    orbit=int(orb[k]),year=dt[k],t=(dt[k]-26.25)*ll.Y,pf=pf[k],u=east[k],v=north[k],
                    y=yy[k],global_y=glob[k],uncal=z[k],s=abs(s[k]),check=res[k]))
    write(I/'hip.csv',scans);write(X/'hip_sources.csv',history);write(X/'hip_rejected.csv',rejected)
def extract(path):
    d=X/'hip';d.mkdir(exist_ok=True)
    url='https://www.cosmos.esa.int/documents/532822/6470227/ResRec_JavaTool_2014.zip/a58ad12e-cffb-f959-0ed5-2ae26899f61a?t=1631109433177&download=true'
    with zipfile.ZipFile(path) as z:
        for h in KEYS.values():
            p='H%06d.d'%h
            (d/p).write_bytes(z.read('ResRec_JavaTool_2014/H%03d/%s'%(h//1000,p)))
    signature=sha(path)
    if (d/'source.txt').is_file():assert signature in (d/'source.txt').read_text()
    (d/'source.txt').write_text(url+'\n'+str(path.stat().st_size)+' bytes\n'+signature+'\n')
if __name__=='__main__':
    if len(sys.argv)>1:extract(Path(sys.argv[1]))
    velocities();hipparcos();write(X/'inputs.csv',files)
