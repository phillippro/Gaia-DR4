"""Sensitivity to spatial dependence, using the same sky blocks across all samples."""
from study import *
from outer_archive import outer_stars
from transfer import effects
from colour import theta,color_scale

SEED=23122573
SPLITS=['train','adjacent','outer']
def cells(ra,dec):
    # Fixed ecliptic axes at J2000. Six longitudes and four equal bands in sin(latitude).
    r,d=np.deg2rad(np.asarray(ra)),np.deg2rad(np.asarray(dec))
    eps=np.deg2rad(23.4392911)
    x=np.cos(d)*np.cos(r)
    y0=np.cos(d)*np.sin(r)
    z0=np.sin(d)
    y=np.cos(eps)*y0+np.sin(eps)*z0
    z=-np.sin(eps)*y0+np.cos(eps)*z0
    lon=np.mod(np.arctan2(y,x),np.pi*2)
    return np.floor(lon*3/np.pi).astype(int)+6*np.minimum(3,np.floor(2*(z+1.)).astype(int))

def train(p,cell,weights):
    n=weights[:,cell].sum(1)
    beta={name:np.zeros((len(n),NTERM)) for name in ['G_only','old','visits']}
    beta['theta']=np.zeros(len(n))
    for group in np.unique(n):
        jj=np.where(n==group)[0]
        # Draw all the original stars in a region with their shared block multiplicity.
        idx=np.repeat(np.tile(p.train,len(jj)),weights[jj][:,cell].ravel()).reshape(len(jj),group)
        assert (np.bincount(idx[0],minlength=len(p.s))[p.train]==weights[jj[0],cell]).all()
        for k in ['G_only','old','visits']:
            beta[k][jj]=fit(p,0,k,idx)
        beta['theta'][jj]=theta(p,0,idx,beta['visits'][jj])
    for k in ['G_only','old','visits']:
        close(beta[k][0],coefs(0,k)[0],1.e-5)
    print('Refitted sky-block draws',len(n),n.min(),n.max(),flush=True)
    return beta

def score(s,B):
    E=s.held()
    K=E.T@E/len(E)
    def cv(b):
        w=np.zeros((len(b),K.shape[1]))
        w[:,0]=1.
        w[:,2]=-b[:,:4]@s.H
        w[:,3:]=-b[:,4:]
        return np.sqrt(np.maximum(0.,np.sum((w@K)*w,axis=1)))
    v=cv(B['visits'])
    z=B['visits'].copy()
    z[:,4]+=B['theta']*color_scale(s.st.color)
    a=effects(s,0,np.zeros((1,NTERM)))-effects(s,0,B['G_only'])
    return np.stack([a[:,1]-.5*(a[:,0]+a[:,2]),cv(B['old'])-v,v-cv(z)])

def medians(x,w):
    # Integer frequencies. The median for an even number of stars averages both centres.
    n=w.sum(1)
    order=np.argsort(x,axis=1)
    y=np.take_along_axis(x,order,axis=1)
    cum=np.take_along_axis(w,order,axis=1).cumsum(1)
    idx=np.arange(len(y))
    low=np.argmax(cum>((n-1)//2)[:,None],axis=1)
    high=np.argmax(cum>(n//2)[:,None],axis=1)
    med=(y[idx,low]+y[idx,high])/2.
    med[n==0]=np.nan
    for j in np.where(n>0)[0][:12]:
        close(med[j],np.median(np.repeat(x[j],w[j])))
    return med

def run():
    p=original()
    a=p.s.iloc[p.train]
    c=cells(a.ra,a.dec)
    rng=np.random.default_rng(SEED)
    delete=1-np.eye(24,dtype=int)
    weights=np.vstack([np.ones((1,24),dtype=int),delete,rng.multinomial(24,np.ones(24)/24,size=BOOT)])
    assert weights[25:].shape==(10000,24)
    b=train(p,c,weights)
    records=[]
    sectors=[dict(batch='train',source_id=s,cell=int(i)) for s,i in zip(a.source_id,c)]
    omit=[]
    for batch,stars,roster in [('adjacent',cohort(),'roster'),('outer',outer_stars(),'outer_roster')]:
        u=table(roster)
        u=u[u.status=='included'].reset_index(drop=True)
        assert list(u.source_id)==[s.sid for s in stars]
        j=cells(u.ra,u.dec)
        sectors.extend(dict(batch=batch,source_id=s,cell=int(i)) for s,i in zip(u.source_id,j))
        values=np.stack([score(s,b) for s in stars],axis=-1)
        ref=table(batch+'_periods').query("method=='median' and model=='G_only'").set_index('source_id')
        close(values[0,0],ref.loc[u.source_id,'contrast'].values)
        check=table(('outer_' if batch=='outer' else '')+'stars').set_index('source_id')
        close(values[1,0],check.loc[u.source_id,'gain'].values)
        if batch=='outer':close(values[2,0],check.loc[u.source_id,'extra_gain'].values)
        for side in ['all','blue','red','screened','caution','orbit']:
            take=np.ones(len(u),bool) if side=='all' else (u.side.eq(side)|u.tier.eq(side)).values
            if np.sum(take)<5:continue
            for k,metric in enumerate(['contrast','visit_gain','interaction_gain']):
                W=weights[:,j[take]]
                x=values[k][:,take]
                z=medians(x,W)
                # Conditioning on the original coefficients separates sensitivity to
                # calibration uncertainty from variation of the evaluation sample.
                fixed=medians(np.broadcast_to(x[0],x.shape),W)
                lo,hi=np.nanquantile(z[25:],[.025,.975])
                flo,fhi=np.nanquantile(fixed[25:],[.025,.975])
                tag=dict(batch=batch,side=side,metric=metric)
                records.append(dict(**tag,n=int(take.sum()),occupied=len(np.unique(j[take])),
                    estimate=z[0],lo=lo,hi=hi,conditional_lo=flo,conditional_hi=fhi,
                    min_delete=np.nanmin(z[1:25]),max_delete=np.nanmax(z[1:25]),
                    draws=int(np.isfinite(z[25:]).sum()),n_train_cells=len(np.unique(c))))
                for cell,point in enumerate(z[1:25]):
                    omit.append(dict(**tag,omitted=cell,train_left=(c!=cell).sum(),eval_left=(j[take]!=cell).sum(),value=point))
        print(batch,'scored',flush=True)
    store_table('sky_cells',sectors)
    store_table('sky_summary',records)
    store_table('sky_omit',omit)
    print(pd.DataFrame(records).query("side=='all'").round(2).to_string(index=False))
if __name__=='__main__':run()

