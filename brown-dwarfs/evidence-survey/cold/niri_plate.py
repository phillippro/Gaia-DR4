"""Plate and parity checks on individual NIRI f/32 exposures of USco.

Positive angles run from north through east. Compare radial distortion
and angular choices against the wide vector. The plate tied to the 2011
Keck wide separation is a sensitivity check only.
"""
from ao_fit import *
NS=AO/'niri'
DEST=NS/'fit'
def asvec(h,tag):
    return np.array([float(h[tag+'_'+u])for u in ('x','y')])
def orient(deg):
    s,c=np.sin(np.deg2rad(deg)),np.cos(np.deg2rad(deg))
    return np.array([[c,s],[-s,c]])
def plate(h,variant='base'):
    a=np.array([[float(h[f'cd{i}{j}'])for j in [1,2]]for i in [1,2]])
    u,d,v=np.linalg.svd(a)
    p=u@v
    assert abs(d.mean()-float(h['scale']))<1.e-7
    assert np.sign(np.linalg.det(p))==int(float(h['sign']))
    assert h['lens']=='IN'
    if variant=='header':return a,0.
    if variant=='affine':p=a/d.mean()
    if variant=='minus':p=orient(-.4)@p
    if variant=='plus':p=orient(.4)@p
    return (21.4 if variant=='gemini'else 21.298)*p,(0. if variant=='flat'else 1.32e-5)
def warp(h,pos,k):
    q=pos-(np.array([float(h['nx']),float(h['ny'])])-1.)*.5
    return q*(1.+k*np.linalg.norm(q))
def diff(h,pos,delta,variant='base'):
    a,k=plate(h,variant)
    return a@(warp(h,pos+delta,k)-warp(h,pos,k))
def matrix(h,pos):
    return np.stack([diff(h,pos,v) for v in np.eye(2)]).T
def add(r,m,U):
    x,y=U
    for j,v in [('E',x),('N',y),('sep',np.hypot(x,y)),('PA',np.degrees(np.arctan2(x,y))%360.)]:
        r[m+'_'+j]=v
def measure(h,xa,xb,d):
    pos=asvec(h,'A')+xa
    wide=asvec(h,'B')+xb-pos
    r={}
    for case in ['base','header','flat','gemini','affine','plus','minus']:
        c=diff(h,pos,d,case);w=diff(h,pos,wide,case)
        add(r,'inner_'+case,c)
        add(r,'outer_'+case,w)
        if case=='base':
            m=np.array([5344.6694555,-2330.7048244])
            alpha=np.degrees(np.arctan2(*m)-np.arctan2(*w))
            s=np.linalg.norm(m)/np.linalg.norm(w)
            add(r,'inner_tied',s*(orient(alpha)@c))
            assert np.linalg.norm(s*(orient(alpha)@w)-m)<1.e-6
    return r
def getdata():
    h=rd(NS/'exposures.csv')
    with np.load(NS/'cutouts.npz')as f:z=f['img'].astype(float)
    assert len(h)==len(z)==142
    assert all(int(r['index'])==j for j,r in enumerate(h))
    return h,z
if __name__=='__main__':
    h,z=getdata();groups=defaultdict(list)
    for i,r in enumerate(h):
        w=measure(r,np.zeros(2),np.zeros(2),np.ones(2))
        groups[r['date'],r['filt'].split('_')[0],r['sec'],r['frames']].append((w,r))
    for part,ls in sorted(groups.items()):
        v=[]
        for j in ['A_pix','A_peak','A_high','B_snr','A_noise','B_peak','B_edge','sky_pa','outer_base_sep','outer_base_PA']:
            u=[float((r if j in r else w)[j]) for w,r in ls]
            v.append(round(np.median(u),2))
        print(*part,len(ls),*v)
