"""Recover velocity tracks using a shared profile and compare the two proposed clocks."""
from decompose import *
from joint import xy,I
obs=np.load('results/v1096.npz')
u=np.arange(-150,181,5.)
df=pd.read_csv('results/tau_lines.csv')
accepted=df.groupby('mjd').gain3_min.min()>2
res=[]
for n in [0,3]:
 v=df[df.template==n].sort_values('JD')
 z=v[v.mjd.isin(accepted[accepted].index)]
 b1=np.median(z.sigma1);b2=np.median(np.r_[z.sigma0,z.sigma2])
 ratio=np.median((z.line_weight0+z.line_weight2)/(2*z.line_weight1))
 T=template(n)(grid[:,None]-u[None,:])
 for j,(y,m) in enumerate(zip(obs['y'],obs['mask'])):
    M=T[m]-T[m].mean(0);F=y[m]-y[m].mean()
    S=M.T@M
    L=np.linalg.cholesky(S+np.eye(len(S))*1e-9)
    Z=np.linalg.solve(L,M.T@F)
    def fun(p):
        central,mid,sep,h=p
        pars=np.array([central,b1,h,mid-sep/2,b2,h*ratio,mid+sep/2,b2,h*ratio])
        return L.T@kernel(u,pars)-Z
    seeds=[[v.v1.iloc[j],.5*(v.v0.iloc[j]+v.v2.iloc[j]),v.v2.iloc[j]-v.v0.iloc[j],.4]]
    seeds+=[[x,33.-x,d,.4] for x in (5,22,33) for d in (12,55,140)]
    best=min([least_squares(fun,p,bounds=([-50,-60,.1,.05],[80,85,190,1.5]),max_nfev=100) for p in seeds],key=lambda a:a.cost)
    center,mid,sep,h=best.x
    res.append(dict(mjd=obs['mjd'][j],jd=obs['t'][j],template=n,resolved=bool(accepted.iloc[j]),central=center,mid=mid,split=sep,narrow_width=b1,broad_width=b2,relative_weight=ratio))
q=pd.DataFrame(res)
q.to_csv('results/tau_tracks.csv',index=False)
x=q.groupby('mjd').mean(numeric_only=True)
print(x[['resolved','central','mid','split']].round(2))
t=x.jd.to_numpy()-2457936.875
tracks=[]
for n,z in list(q.groupby('template'))+[('mean',x)]:
 Y=z.central.to_numpy();U=z.mid.to_numpy();D=z.split.to_numpy();ix=z.resolved.to_numpy().astype(bool)
 k=np.polyfit(Y[ix],U[ix],1)
 print('n, slope, intercept, correlation',n,k,np.corrcoef(Y[ix],U[ix])[0,1])
 for label,el in [('known',I['tau']['cat'][0]),('proposed',I['tau']['model']['elements'][2]),('known circular',[I['tau']['cat'][0][0],0,0]),('proposed circular',[I['tau']['model']['elements'][2][0],0,0])]:
    K=xy(t,[el],True)
    B=np.c_[np.ones(len(Y)),K]
    b=np.linalg.lstsq(B,Y,rcond=None)[0]
    r=Y-B@b;leave=r/(1-(B*np.linalg.pinv(B).T).sum(1))
    # Exchange both similar side peaks as needed, with no constant in their velocity difference
    sgn=np.where((np.arange(2**(len(Y)-1))[:,None]>>np.arange(len(Y)))&1,-1,1)
    target=D*sgn
    c=target@np.linalg.pinv(K).T
    err=np.sqrt(np.mean((D-np.abs(c@K.T))**2,axis=1))
    tracks.append(dict(template=n,timing=label,period=el[0],e=el[1],center_rms=np.std(r),center_LOO_rms=np.mean(leave**2)**.5,split_rms=err.min(),central_K=np.linalg.norm(b[1:]),corr_resolved=np.corrcoef(Y[ix],U[ix])[0,1],slope_resolved=k[0]))
print(pd.DataFrame(tracks).tail(4).to_string(index=False))
pd.DataFrame(tracks).to_csv('results/tau_timing.csv',index=False)
# Profile the absolute velocity split for a circular pair over 0.5-60 d. Search aliases, including half period degeneracy.
d=x.split.to_numpy()
t0=t.min();f=np.arange(1/60,2,1/(np.ptp(t)*16))
def scan(f):
    phase=tau_local*f[:,None]*(t-t0)
    c=np.cos(phase);s=np.sin(phase)
    best=np.ones(len(f))*1.e20
    for p in np.arange(0,180,2)*np.pi/180:
        g=np.abs(c*np.cos(p)+s*np.sin(p))
        score=np.sum(d**2)-np.sum(g*d,axis=1)**2/np.sum(g*g,axis=1)
        best=np.minimum(best,score)
    return np.sqrt(best/len(t))
tau_local=2*np.pi
score=scan(f)
peaks=find_peaks(-score,distance=6)[0]
sel=peaks[np.argsort(score[peaks])[:20]]
pd.DataFrame(dict(period_d=1/f[sel],split_rms=score[sel])).to_csv('results/tau_aliases.csv',index=False)
print('top circular split aliases',np.c_[1/f[sel],score[sel]][:6])
