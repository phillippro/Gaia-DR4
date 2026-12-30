"""Search for unmodeled fields around their commanded centers. The reference
coordinates come from the preceding wide-orbit survey and do not select a peak.
"""
from fringe import *
def refpos(k,t):
    if k=='gqlup':return np.array([-699.876,112.491])
    x=json.loads(next(r['parameters'] for r in csv.DictReader(open(D/'external_orbits.csv')) if r['hd']==k))
    a,e,i,w,O,M,ma,mb,plx=x
    M+=2*np.pi*(t-57936.375)/365.25*np.sqrt((ma+mb/1047.35)/a**3)
    E=M
    for _ in range(15):E-=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
    X=a*(np.cos(E)-e);Y=a*np.sqrt(1.-e**2)*np.sin(E)
    u=np.cos(w)*X-np.sin(w)*Y;v=np.sin(w)*X+np.cos(w)*Y
    return plx*np.array([np.sin(O)*u+np.cos(O)*np.cos(i)*v,np.cos(O)*u-np.sin(O)*np.cos(i)*v])
def lookup(i):
    r=list(csv.DictReader(open(D/'additional.csv')))[i]
    key=r['key'];ref=refpos(r['hd'],float(r['mjd']));print(key,ref,flush=True)
    with np.load(D/'additional.npz') as z:d={n.split('__')[1]:z[n] for n in z.files if n.split('__')[0]==key}
    return key,ref,d
def extra(i):
    key,ref,d=lookup(i)
    rng=np.random.default_rng(739002+i);results=[]
    for cfg in parts(key):
        m=Score(key,d,cfg)
        g=np.arange(-28.,28.01,.32);X,Y=np.meshgrid(m.cx+g,m.cy+g);m.shape=X.shape;X=X.ravel();Y=Y.ravel()
        C,V=m.interpolate(X,Y)
        for mode in ['file','delay','phase','epoch']:
            row=m.solve(mode,X,Y,C,V,ref,None);row['mjd']=m.mid
            row['ref_kind']='published' if key.startswith('gqlup') else 'prior_orbit'
            results.append(row)
            print(key,m.tag,mode,round(row['east'],3),round(row['north'],3),round(row['distance'],3),flush=True)
        if m.tag=='nominal':
            save('extra_bootstrap_'+key,[m.boot(X,Y,C,V,ref,None,rng)])
            a=m.score('file',C,V);b=m.score('delay',C,V)
            np.savez_compressed(D/('extra_map_'+key+'.npz'),e=X.reshape(m.shape)[0,::2],n=Y.reshape(m.shape)[::2,0],ref=ref,
                                peak=a.reshape(m.shape)[::2,::2],delay=b.reshape(m.shape)[::2,::2])
    save('extra_peaks_'+key,results)
if __name__=='__main__':extra(int(sys.argv[1]))

