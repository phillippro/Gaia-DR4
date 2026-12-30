"""Extract both components of USco 1610-1913 from the NIRC2 frames.

A sets the pointing. The absolute catalog vector defines a coarse search
box for B, not the quoted location. Preserve both possible orientations
and a no-distortion branch for explicit calibration checks.
"""
from ao_find import *
from ao_scale import location
from scipy.ndimage import map_coordinates
S0=A/'stamps'
def forced(root,k='w34'):
    m=rd(A/f'headers_{k}.csv')
    p={int(v['i']):v for v in rd(A/f'peaks_{k}.csv')if v['rank']=='0'}
    folder=root/'nirc2'/k
    def read(i):
        h=m[i]
        return fits.getdata(folder/h['file']).astype(np.float32)/float(h['nexp'])
    out=[];chips=[];blanks=[]
    for h in m:
        i=int(h['i'])
        if h['pupil']!='clear' or h['cam']!='narrow' or i not in p:continue
        # The header-centred coordinates are uncertain. Re-center on A
        # in each image, then perform the same search at every season.
        d=p[i];a=np.array([float(d['x']),float(d['y'])])
        pa=np.deg2rad(float(h['pa']))
        z=np.array([float(h['E_BA']),float(h['N_BA'])])*1.e3
        b=a+np.array([[-np.cos(pa),np.sin(pa)],[np.sin(pa),np.cos(pa)]])@z/float(h['px'])
        if (b<15.).any()or b[0]>int(h['nx'])-16 or b[1]>int(h['ny'])-16:continue
        a=a.astype(int);b=np.rint(b).astype(int)
        X=read(i)
        def both(X):
            return np.stack([patch(X,*a,45),patch(X,*b,45)])
        ab=both(X)
        use=[int(q) for q in h['refs'].split()]
        if use:ref=np.nanmedian(np.stack([both(read(j))for j in use]),axis=0)
        else:ref=np.zeros_like(ab)
        idx=len(chips);chips.append(ab);blanks.append(ref)
        out.append(dict(**h,ax=a[0],ay=a[1],bx=b[0],by=b[1],index=idx))
    S0.mkdir(exist_ok=True,parents=True)
    save(S0/f'{k}_AB.csv',out)
    np.savez_compressed(S0/f'{k}_AB.npz',data=np.array(chips)[:,:,5:-5,5:-5],reference=np.array(blanks)[:,:,5:-5,5:-5])
    print(k,'both',len(out),flush=True)
def astrometry(root,k='w34'):
    obs={r['i']:r for r in rd(S0/f'{k}_AB.csv')}
    rows=[]
    vals=rd(A/'solutions'/f'centres_{k}.csv')
    ext=A/'solutions'/f'precise_{k}.csv'
    if ext.is_file():vals+=rd(ext)
    for v in vals:
        h=obs[v['i']]
        x=[float(h['ax'])+float(v['xa']),float(h['bx'])+float(v['xb'])]
        y=[float(h['ay'])+float(v['ya']),float(h['by'])+float(v['yb'])]
        z=np.array([x,y])
        q={**h,**v}
        for mode in ['sky','header','other','raw','flip','noscale']:
            d=location(root,h,z,mode,mode!='noscale')
            E,N=d[:,1]-d[:,0]
            q[mode+'_E']=E;q[mode+'_N']=N
            q[mode+'_sep']=np.hypot(E,N);q[mode+'_PA']=np.rad2deg(np.arctan2(E,N))%360.
        rows.append(q)
    save(A/f'{k}_relative.csv',rows)
    print(k,'relative',len(rows),flush=True)
if __name__=='__main__':
    if sys.argv[2]=='prepare':forced(Path(sys.argv[1]))
    else:astrometry(Path(sys.argv[1]))
