"""Check off-grid angular and period enclosures against direct sky tracks."""
from envelope import *
from hipparcos import records,weighted
from audit_geometry import direct
from common import loss_mesh
def run():
    d,c=get()
    f=records()
    rng=np.random.default_rng(2026122615)
    out=[]
    models={}
    for name in TAGS+('median_visits_K35','median_visits_freeAL','weighted_visits_freeAL'):
        rule=c.loc[c.tag==name,'nuisance'].iloc[0]
        models[name]=(d,operator(d,rule),d[name+'_held'].values)
    for mode in ['group','global']:
        A,b,_=weighted(f,mode)
        models[mode]=(f,A,b)
    # Check both cell boundaries and random interiors. Include the periodic seam.
    for pi,pf in [(373.6,379.4),(379.4,385.2),(385.2,391.),(391.,396.8)]:
        grid=np.linspace(pi,pf,117)
        for a in [350.,590.]:
            for s in (-1,1):
                m=1024
                N=1024
                p=np.r_[rng.uniform(pi,pf,N-4),pi,pf,pf-1e-10,pi+1e-9]
                arg=np.r_[rng.uniform(0,2*np.pi,N-4),0.,2*np.pi-1e-9,1.e-10,2*np.pi-1.e-10]
                epoch=rng.uniform(-np.pi,np.pi,N)
                node=np.pi/2-arg+s*epoch
                K=np.r_[rng.uniform(0,5,N-4),0.,5.,5.,0.]
                inc=np.arcsin(K*KFACTOR*p/a)
                if s>0:inc=np.pi-inc
                i=np.clip(np.searchsorted(grid,p,side='right')-1,0,len(grid)-2)
                j=np.floor(arg*m/(2*np.pi)).astype(int)
                for name,(df,L,v) in models.items():
                    g=Geometry(df,'base',grid,custom=L)
                    lo,upper=loss_mesh(g,v,s,a,5.,m)
                    sky=direct(df,p,a,inc,node,epoch)
                    q=np.mean((v-sky@L.T)**2,axis=1)/rms(v)**2-1.
                    margin=q-lo[i,j]
                    assert margin.min()>=-1e-8,(name,margin.min())
                    out.append(dict(tag=name,radius=a,sense=s,first=pi,last=pf,n=N,smallest_margin=margin.min()))
    save('cell_audit',out)
    print(len(out)*N,'cell inequalities verified. Minimum slack',pd.DataFrame(out).smallest_margin.min())
if __name__=='__main__':run()
