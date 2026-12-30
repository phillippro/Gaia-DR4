"""Localize coherent Fourier signals on the detector.

Use a separate pair of quadratures per sector. Under each competing
location its fitted amplitudes are reprojected on every other source.
Joint signs preserve the full spatial and quadrature noise correlation.
"""
from select_list import *
import numpy as np,os,sys,zlib
from itertools import product
U=P/'ffi'/'mapping'
NAMES=dict(rot=-.277,fast=.329,ztf=0.)
LET='ABCD'
def generate(source,model,name,scheme,n):
    sec=[15,22,48,49,75,76] if source=='FFI'else [15,22,75,76]
    # Share signs across spatial models on the same temporal partition.
    gen=zlib.crc32(str(['spatial1',source,scheme,name,n]).encode())
    rng=np.random.default_rng(gen)
    meta=dict(source=source,method='slow',model=model,name=name,scheme=scheme,n=n,seed=gen,sectors=len(sec))
    base=np.zeros(4)
    raw=np.zeros((n,4))
    boot=np.zeros((n,4))
    under=np.zeros((n,4,4))
    extra=np.zeros((n+1,4,4))
    joint=np.zeros((n+1,2,4))
    weight=np.zeros(4)
    xy=np.zeros((n+1,3))
    score=0.;check=0.;rank=0
    with np.load(U/f'amp_{source}_slow_{model}.npz')as f:
        for s in sec:
            a=lambda k:f[f'{s}_{name}_{k}'].astype(float)
            V=a('cov');M=a('value');E=a(scheme);G=a('gram');g=a('gain')
            assert E.shape[1:]==M.shape==(2,11)
            assert np.min(np.linalg.eigvalsh(G))>0 and np.max(abs(G.diagonal()-1.))<1.e-6
            L=np.linalg.inv(np.linalg.cholesky(V))
            # Identity between all four simultaneously fitted amplitudes
            # and their independent projections. Test *every* block.
            H=np.concatenate((M[None],E))
            err=abs((H[:,:,:4]*g)@G-H[:,:,4:8]).max()
            check=max(err,check);assert err<3.e-6
            signs=rng.integers(0,2,(n,len(E)),dtype=np.int8)*2-1
            perturb=(signs@E.reshape(len(E),-1)).reshape(n,2,11)
            z=L@M[:,4:8];e=L@perturb[:,:,4:8]
            rank+=len(E)
            base+=(z*z).sum(0)
            raw+=np.sum(e*e,1)
            boot+=np.sum((z+e)**2,1)
            # One hypothesized origin. Look for excess power at any of
            # the other sources, orthogonal to its fitted response.
            for k in range(4):
                mean=z[:,k,None]*G[k]
                under[:,k]+=np.sum((mean+e)**2,1)
                den=np.maximum(1.-G[k]**2,1.e-8)
                extra[0,k]+=np.sum((z-mean)**2,0)/den
                extra[1:,k]+=np.sum((e-e[:,:,k,None]*G[k])**2,1)/den
            vals=np.concatenate((M[None],perturb))
            prec=g**2/np.diag(np.linalg.inv(G))*(2./np.trace(V))
            joint+=vals[:,:,:4]*prec
            weight+=prec
            # Local centroid linearization about A. Use only as a
            # diagnostic when there is coherent flux at that position.
            h=g[0]**2*(2./np.trace(V))
            xy+=vals[:,0,8:11]*h
            score+=h
    xy/=score
    joint/=weight
    wave=joint[0];J=joint[1:]
    ans=[]
    for k,label in enumerate(LET):
        c=J[:,:,k];b=wave[:,k]
        C=c.T@c/n;W=np.linalg.inv(C)
        amp=np.linalg.norm(b)
        phi=NAMES[name]+np.arctan2(b[1],b[0])/(2.*np.pi)
        obs=b@W@b;power=((c@W)*c).sum(1)
        competitors=[j for j in range(4)if j!=k]
        best=max(competitors,key=lambda j:base[j])
        # Center the null on the fitted location. The statistic is the
        # best improvement among all three other pre-specified positions.
        delta=base[best]-base[k]
        delta0=np.max(under[:,k,competitors],axis=1)-under[:,k,k]
        q=np.max(extra[:,k,competitors],axis=1)
        p=lambda x:(1.+sum(x))/(1.+n)
        result=dict(**meta,site=label,blocks=rank,check=check,score=base[k],other=LET[best],gap=-delta,
                    exceed=p(raw[:,k]>=base[k]),win=np.mean(np.argmax(boot,1)==k),gap_p=p(delta0>=delta),
                    add=q[0],add_p=p(q[1:]>=q[0]),quadratic=obs,joint_p=p(power>=obs),amplitude=amp,
                    phase=(phi+.5)%1.-.5,cos=b[0],sin=b[1],cos_err=C[0,0]**.5,sin_err=C[1,1]**.5,
                    cov=C[0,1],weight=weight[k],centroid_valid=0)
        if k==0:
            for j,key in enumerate(['ampA','along','across']):
                result[key+'_flux']=xy[0,j]
                result[key+'_noise']=np.std(xy[1:,j])
            if xy[0,0]>4.*np.std(xy[1:,0]):
                pos=xy[0,1:]/xy[0,0]
                sim=xy[0]+xy[1:]
                d=sim[:,1:]/sim[:,:1]
                result['centroid_valid']=1
                for j,key in enumerate(['along','across']):
                    result[key]=pos[j];result[key+'_lo'],result[key+'_hi']=np.percentile(d[:,j],[2.5,97.5])
        ans.append(result)
    return ans
def main():
    tag=sys.argv[1];n=int(sys.argv[2]);job=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    source,model,name=list(product(('FFI','TP'),('shape','motion','plane'),list(NAMES)))[job]
    out=U/tag;out.mkdir(exist_ok=True)
    a=[]
    for scheme in ['short','long']:
        a+=generate(source,model,name,scheme,n)
    save(out/f'coherent_{job:02d}.csv',a,list(dict.fromkeys(k for r in a for k in r)))
    for r in a:print(r['scheme'],r['site'],r['score'],r['joint_p'],r['gap_p'],r['add_p'],r['win'])
if __name__=='__main__':main()
