"""Contrast line velocities after allowing any translation on each date.
The estimated line coefficients have no Gaussian priors. This is a
diagnostic of the measurements, conditional on the archived waveforms.
"""
import numpy as np,sys
import line_colors as co
import clock_fit as cl
from profile_merge import inverse,symmetric
from scipy.linalg import helmert
from scipy.stats import chi2,f,ncx2
from scipy.optimize import brentq
from functools import lru_cache
bg=co.bg
OUT=co.OUT
KEYS=co.KEYS
# For velocity-like terms km/s -> m/s. Unit intensity is a 10% change
# between normalized 1700 K and 1900 K spectra. Express as percent.
UNITS=np.array([1000.,1000.,1000.,1000.,10.,1000.,1000.])
def pack(mode,omit=(),cal=.55,folder=OUT,cols=None):
    T,Q,P,b,R=co.pool(mode,omit,cal,folder)
    n=len(Q);j0=slice(None,n)
    if cols is None:cols=list(range(len(KEYS)))
    assert cols[:4]==[0,1,2,3] and len(set(cols))==len(cols)
    ids=np.concatenate([np.arange(n*k,n*(k+1))for k in cols])
    W=P[ids][:,ids];M=P[ids];v=b[ids]
    V=inverse(W);x=V@v
    # Free shifts guarantee no direct response to an arbitrary velocity.
    err=max(abs(V@W-np.eye(len(V))).max(),abs(V[n:]@M[:,j0]).max())
    assert err<.000001
    # Reconstruct contrasts using Schur complements removing *all*
    # nightly shifts and allowed profile changes before estimation.
    ii=np.arange(n,4*n);rest=np.setdiff1d(np.arange(len(ids)),ii)
    A=W[ii][:,rest]@inverse(W[rest][:,rest])
    S=symmetric(W[ii][:,ii]-A@W[rest][:,ii])
    xc=np.linalg.solve(S,v[ii]-A@v[rest])
    assert abs(x[ii]-xc).max()<1.e-7 and abs(V[ii][:,ii]-inverse(S)).max()<1.e-7
    ref=np.linalg.solve(W[:n,:n],v[:n])
    if not omit and cal==.55 and folder==OUT:
        with np.load(co.H/'fit_standard.npz')as z:
            np.testing.assert_array_equal(z['T'],T)
            np.testing.assert_allclose(ref,z['v'],atol=1.e-7)
    t=bg.col([bg.read(co.D/'epochs.csv')[k] for k in T],'bjd')
    w=np.repeat(UNITS[cols],n)
    return dict(t=t,T=T,n=n,Q=Q,cols=np.array(cols),y=w*x,C=(w[:,None]*V)*w,
          rigid=ref*1000.,identity=err,resp=w[:,None]*(V@R[ids])/np.repeat(UNITS,n))
@lru_cache(None)
def threshold(alpha=.05,power=.95,df=3):
    z=chi2.isf(alpha,df)
    return brentq(lambda l:ncx2.sf(z,df,l)-power,0.,1000.)
def gls(X,y,C):
    U=X.T@inverse(C);B=inverse(U@X);D=B@U;m=D@y
    r=y-X@m;score=m@np.linalg.solve(B,m)
    return m,B,D,score,r@np.linalg.solve(C,r)
def extract(z,rows=range(1,4),keep=None):
    t=z['t'];Q=z['Q'];n=len(Q)
    if keep is None:keep=np.ones(len(t),bool)
    V=helmert(sum(keep))@np.eye(len(t))[keep]
    ix=[list(z['cols']).index(i)for i in rows]
    M=np.kron(np.eye(len(z['cols']))[ix],V@Q.T)
    return t,V,M@z['y'],symmetric(M@z['C']@M.T),M@z['resp']
def analyze(z,window='full',clock='one',prepare=False):
    t=z['t']
    low=np.min(abs(t[:,None]-cl.Y[np.array([1,2,11,12]),0]),axis=1)<.1
    years=1+np.array(t>2460500,int)+np.array(t>2460900,int)
    if window.startswith('i_'):ok=np.arange(len(t))!=int(window.split('_')[1])
    else:ok=dict(full=t>0,no_low=~low,no1=years!=1,no2=years!=2,no3=years!=3,
                shared=np.min(abs(t[:,None]-cl.Y[:,0]),axis=1)<.1)[window]
    g=cl.template(t)
    v=cl.ref1[2].copy();v[0,2]+=np.pi/2.
    H=dict(one=g[:,:1],two=g[:,1:],ortho=np.c_[g[:,0],cl.orb(t-cl.T0,v)[:,0]])[clock]
    t,V,y,C,U=extract(z,keep=ok)
    A=V@H;r=A.shape[1];X=np.kron(np.eye(3),A)
    m,B,D,score,rest=gls(X,y,C)
    df=len(y)-len(m)
    W=np.kron(np.eye(3),V)
    out=dict(clock=clock,window=window,dates=int(sum(ok)),dimension=len(m),identity=z['identity'],
      total=score+rest,dof=len(y),total_p=chi2.sf(score+rest,len(y)),
      gain=score,p=chi2.sf(score,len(m)),residual=rest,red=rest/df,
      Fp=f.sf(score/len(m)/(rest/df),len(m),df))
    # A small displacement in each direction measured with the finer
    # template. Multiplying this by the true amplitudes gives linear
    # leakage into the estimated chromatic coefficients.
    L=D@U@np.kron(np.eye(len(KEYS)),z['Q']@H)
    for k,key in enumerate(KEYS[1:4]):
        i=k*r
        out.update({key:m[i],key+'_sd':np.sqrt(B[i,i]),
            key+'_z':m[i]/np.sqrt(B[i,i]),key+'_gain':L[i,(k+1)*r],
            key+'_leak':L[i,0],key+'_leak_odd':L[i,6*r],
            key+'_power95':np.sqrt(threshold(df=len(m))/inverse(B)[i,i])})
        if r==2:out.update({key+'2':m[i+1],key+'2_sd':np.sqrt(B[i+1,i+1])})
    for i,j in [(0,1),(0,2),(1,2)]:out['corr%d%d'%(i+1,j+1)]=B[i*r,j*r]/np.sqrt(B[i*r,i*r]*B[j*r,j*r])
    # A separate estimate of each phase amplitude allowing every other
    # component to have *arbitrary* variation on each date.
    for j in z['cols']:
        _,V0,y0,C0,_=extract(z,[j],ok)
        m0,B0,_,s0,r0=gls(A,y0,C0)
        key=KEYS[j]+'_free'
        out.update({key:m0[0],key+'_sd':np.sqrt(B0[0,0]),key+'_red':r0/(len(y0)-r)})
    if prepare:return out,(y,C,m,B,X,D,A,ok,L)
    return out
def tests():
    yield 'base',(),.55,None
    for mode in co.MODES:
        if mode!='base':yield mode,(),.55,None
    yield 'base',(),1.,None
    yield 'base',(),.55,list(range(4))
    yield 'base',(),.55,[0,1,2,3,5,6]
    s=[(h,float(bg.read(OUT/f'check_{h:02d}.csv')[0]['r']))for h in co.eligible()]
    for cut in (.4,.6):
        yield 'base',tuple(h for h,v in s if v<cut),.55,None
    for h in co.eligible():yield 'base',(h,),.55,None
def compute():
    summaries=[];night=[];line=[]
    for i,(mode,omit,cal,cols)in enumerate(tests()):
        z=pack(mode,omit,cal,OUT,cols)
        token=dict(k=i,mode=mode,omitted='|'.join(map(str,omit)),cal=cal,keys='|'.join(KEYS[k]for k in z['cols']))
        windows=['full','no_low','no1','no2','no3','shared']
        if not i:windows+=['i_%02d'%j for j in range(len(z['t']))]
        if i>=10:windows=['full','no_low']
        for w in windows:
            for a in (['one','two','ortho']if w=='full'else['one']):
                v,(_,_,m,B,X,D,A,ok,L)=analyze(z,w,a,True)
                summaries.append(dict(token,**v))
                if w=='full' and a=='one':
                    print(i,*[round(v[k],4) for k in ('temperature','strength','wavelength','p','red','Fp')],flush=True)
                    for j,name in enumerate(KEYS[1:4]):
                        d=dict(token,variable=name)
                        for l,k in enumerate(KEYS):d[k]=L[j,l]
                        line.append(d)
        if i<10:
            for j in z['cols']:
                t,V,y,C,_=extract(z,[j])
                val=V.T@y;e=np.sqrt((V.T@C@V).diagonal())
                for u,k in enumerate(z['T']):
                    night.append(dict(token,variable=KEYS[j],ix=k,bjd=t[u],value=val[u],sd=e[u]))
        if not i:
            np.savez_compressed(OUT/'reference.npz',**z)
            assert abs(np.std(z['Q'].T@z['rigid']))>60.
    for name,d in [('tests',summaries),('epochs',night),('response',line)]:bg.save(OUT/(name+'.csv'),d)
def altered():
    from color_insert import OUT as A,TESTS
    ref=analyze(pack('base'));rows=[]
    for j,k in enumerate(TESTS):
        for sign in (1,-1):
            name=('p'if sign>0 else'n')+k
            v=analyze(pack(name,folder=A))
            amp=TESTS[k][1]*sign*UNITS[TESTS[k][0]]
            d=dict(perturb=k,sign=sign,input_value=amp,**v)
            for h in ['temperature','strength','wavelength']+[k+'_free'for k in KEYS]:
                d['delta_'+h]=v[h]-ref[h]
            rows.append(d)
            print(k,sign,*[round(d['delta_'+h],3)for h in ['common_free','temperature','strength','wavelength','intensity_free','odd_free']],flush=True)
    bg.save(OUT/'changes.csv',rows)
if __name__=='__main__':
    if 'altered'in sys.argv:altered()
    else:compute()

