"""Add the Hipparcos IAD on A to two Gaia tracks and optional B plates.

Frame offsets and spin are correlated nuisance parameters. Hipparcos
uncertainties are independent of either Gaia jitter. The early positions
are never entered twice through a catalogue solution or a second release.
"""
from photo import *
from scipy.linalg import block_diag,solve_triangular
from functools import lru_cache
HP=HERE/'hip'
@lru_cache(None)
def raw(k):return [r for r in read(HP/'series.csv') if r['key']==k and r['accepted']=='1']
def frame(h,option):
    k=h.key;tags=set(option.split('_'))
    assert h.K==15
    obs=raw(k)
    assert obs and all(r['role']=='A'for r in obs)
    tag='global_y' if 'global'in tags else 'uncal' if 'unframed'in tags else 'y'
    t,u,v,y,s,pf,yr,dc=np.array([ll.qrow(x,'t','u','v',tag,'s','pf','year','unshift') for x in obs]).T
    if 'zeropoly'in tags:y+=dc
    n=len(y)
    # Constant frame offset (mas) and spin (mas/yr), and independent
    # along-scan residual floor. The two coordinates share each time term.
    pos,spin,extra=1.,.22,.6
    if 'generous'in tags:pos,spin,extra=2.,.44,1.
    if 'aligned' in tags:pos,spin,extra=.45,.12,.3
    if 'freepos'in tags:pos=40.
    x=np.c_[pos*u,pos*v,spin*yr*u,spin*yr*v]
    C=np.diag(s*s+extra*extra)+x@x.T
    co=h.corr;r=h.data[:h.nGaia,0];v0=h.data[:h.nGaia,8]-1.
    g=1.+t*((r@v0)/(r@r))
    y0=y-u*(co[0]+co[2]*t*g/Y)-v*(co[1]+co[3]*t*g/Y)
    out=np.c_[t,u,v,y0,np.ones(n),pf,np.zeros((n,2)),g,np.zeros((n,2))]
    return out,C
def attach(h,option='hip'):
    if 'none'in option.split('_'):return
    if 'tightacc'in option or 'orbitacc'in option or 'wideacc'in option:
        # In wide systems the maximum gravitational curvature at
        # projected distance R is 4 pi^2 M pi/R^2. A separate wider
        # option leaves room for additional long-period accelerations.
        z=systems[h.key];rr=float(z['projected_au']);pi=float(z['plx_A'])
        a=T*T*pi*h.meta[3]/rr**2
        h.meta[5]=.002 if 'tightacc'in option else .080 if 'wideacc'in option else max(.00008,a)
    rows,C=frame(h,option);n=len(rows)
    h.C=block_diag(h.C,C)if h.ng>h.nGaia else C
    h.data=np.ascontiguousarray(np.vstack((h.data,rows)))
    h.xy=[(k,np.vstack((y,np.zeros((n,4)))))for k,y in h.xy]
    h.ng+=n;h.ntail=h.ng-h.nGaia
    assert len(h.C)==h.ntail
    h.rebuild()
    h.Linv=np.ascontiguousarray(solve_triangular(np.linalg.cholesky(h.C),np.eye(h.ntail),lower=True))
    h.engine.wd_attach_plate(h.ptr,h.ntail,h.Linv.ctypes.data)
    # Request inspection against the full covariance, including cases
    # where the only non-Gaia series is Hipparcos.
    h.tags.add('ps')
    h.hip_n=n;h.hip_option=option
def joint_photo(obj,option='hip'):
    h=obj.h;before=h.ng
    attach(h,option)
    if h.ng==before:return
    obj.p=np.ascontiguousarray(h.data[:,5]);obj.pp=obj.p.ctypes.data
    obj.channel=np.pad(obj.channel,(0,h.ng-before));obj.cp=obj.channel.ctypes.data
    assert h.ng==len(obj.channel)
def validate(k):
    rows=[];rng=np.random.default_rng(nam('hip_verify_'+k))
    for op in ['hip','generous','global','aligned','orbitacc','tightacc','wideacc']+(['zeropoly','freepos']if k=='w05'else []):
        for m in (0,1,2):
            h=Test(k+'-fine-deltaPi',m)
            attach(h,op)
            errors=[]
            for j,c in enumerate(rng.uniform(.02,.9,size=(5,h.npar))):
                h.model=min(3,j)
                h.u[14:21]=[331.52,.95,.4,.001,.86,-1.7,.1]
                h.u[21:28]=[114.,.68,.12,.04,-.44,2.,.1]
                errors.append(h.inspect(c))
            row=dict(key=k,op=op,mask=m,nG=h.nGaia,nH=h.hip_n,n=len(errors),err=max(errors),sA=h.meta[5])
            if k=='w21'and m==2:
                z=Photo(k,'std');joint_photo(z,op)
                z.h.model=3;z.h.u[14:28]=h.u[14:28]
                cc=rng.uniform(.2,.55,size=(4,13))
                row['photo']=max(z.inspect(r) for r in cc if z.decode(r))
            rows.append(row)
    write(HP/(k+'_verify.csv'),rows)
    print(k,len(rows),max(r['err']for r in rows),max(r.get('photo',0.)for r in rows))
def main():
    idx=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    keys=sys.argv[1].split(',')
    validate(keys[idx])
if __name__=='__main__':main()
