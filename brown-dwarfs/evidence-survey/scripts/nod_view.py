"""Agreement of two CRIRES+ nod extractions on B. Never pool their odds.

Use unregularized contrasts for difference tests. For the comparison to
the archive show the quoted posterior-mean asymmetry with the same prior.
Errors on the two nods may be correlated. The chi-squares describe scale
under independence and are not a calibrated null test.
"""
from robust_summary import *
import numpy as np
import hashlib
O=D/'spectral/nods'
H=D/'spectral/profiles'
def indexed(rows,keys):
    grouped=group(rows,keys)
    assert max(map(len,grouped.values()))==1
    return {k:g[0] for k,g in grouped.items()}
def mat(a,keys):
    return np.array([[float(r[k]) for k in keys.split()] for r in a])
def measures(r,name,fields,rows):
    r[name+'_n']=len(rows)
    for k in fields.split():
        a=floats(rows,k)
        assert a
        r[name+'_'+k]=median(a)
def observations():
    m=[r for r in stack('spectral/nods/metadata_??.csv') if int(r['ix'])!=12];frames=indexed(read(O/'frames.csv'),'dp')
    trace=group(stack('spectral/nods/trace_??.csv'),'ix beam')
    cal=group(stack('spectral/nods/cal_??.csv'),'ix beam')
    good={(a['h'],a['name']) for a in stack('spectral/nods/tested_full_??.csv') if a['ok']=='True'}
    e=read('spectral/epochs.csv');s=[]
    assert len({r['name'] for r in m})==len(m)==44
    assert len({r['sha'] for r in m})==44
    for r in m:
        k,b=r['ix'],r['beam'];f=frames[(r['name'],)]
        assert f['ix']==k and r['nod']=='AB'[int(b)]
        assert hashlib.sha256((O/('raw_%02d.npz'%int(k))).read_bytes()).hexdigest()==r['extraction_sha']
        info=dict(ix=k,beam=b,nod=r['nod'],date=e[int(k)]['date'],season=e[int(k)]['season'],
          angle=r['angle'],slit=r['slit'],throw_arcsec=r['throw'],duration=r['exptime'],
          bjd=f['bjd'],berv=f['berv'],airmass=f['airmass'])
        c=[a for a in cal[k,b] if (a['h'],'opt'+r['nod']) in good and float(a['se'])<.70]
        t=[a for a in trace[k,b] if a['h'] in {z['h'] for z in c}]
        measures(info,'image','center trace_rms width offset spatial_skew sn corr lag',t)
        measures(info,'cal','shift slope curve dry water width se rms',c)
        s.append(info)
    return s
def solution(label):
    z=np.load(H/f'fit_{label}.npz')
    u=len(z['Q']);P=z['M'].copy()
    if len(P)>u:P[u:,u:]-=np.eye(len(P)-u)/float(z['sd'])**2
    V=np.linalg.inv(P)
    assert np.linalg.eigvalsh(V).min()>0
    a=V@z['b']
    return z['T'],z['Q'],a,V
def correlation(x,y,Z):
    xy=np.stack([x,y],axis=1);d=xy-Z@np.linalg.lstsq(Z,xy,rcond=None)[0]
    return np.corrcoef(d.T)[0,1]
def diagnostics():
    raw=indexed(observations(),'ix beam')
    a=read(O/'night_full.csv')
    o=indexed(a,'ix case extraction');stats=[];associations=[]
    for method in ['opt','dry','box']:
        for case in ['rigid','wide','narrow']:
            if not (H/f'fit_{method}A_{case}.npz').exists() or not (H/f'fit_{method}B_{case}.npz').exists():continue
            T,Q,x,V=solution(method+'A_'+case)
            t,q,y,W=solution(method+'B_'+case)
            assert np.array_equal(T,t) and np.allclose(Q,q)
            u=len(Q);p=lambda k:slice(k*u,(k+1)*u)
            m=[raw[str(k),'0'] for k in T];n=[raw[str(k),'1'] for k in T]
            seasons=np.eye(3)[mat(m,'season').astype(int).ravel()-1]
            for i,title in enumerate(['rigid'] if case=='rigid' else ['velocity','even','odd']):
                j=p(i)
                D=V[j,j]+W[j,j];b=x[j]-y[j];e=Q.T@b
                pa,pb=Q.T@x[j],Q.T@y[j]
                r=dict(method=method,case=case,term=title,n=len(t),
                    r=np.corrcoef(pa,pb)[0,1],r_deseason=correlation(pa,pb,seasons),
                    sd_first=np.std(pa),sd_second=np.std(pb),sd_diff=np.std(e),
                    expected=np.sqrt(np.trace(D)/len(T)),chi=b@np.linalg.solve(D,b),df=u)
                if title=='odd':
                    for j,c in enumerate(['A','B']):
                        d=mat([o[str(k),case,method+c] for k in T],'rigid').ravel()
                        other=[pb,pa][j];Z=mat([m,n][j],'berv')
                        r.update({'r_rigid'+c+'_other_odd':np.corrcoef(d,other)[0,1],
                         'r_rigid'+c+'_other_odd_season':correlation(d,other,seasons),
                         'r_rigid'+c+'_other_odd_scan':correlation(d,other,np.column_stack((seasons,Z,Z**2)))})
                if method=='opt' and case in ('rigid','wide'):
                    for k in 'image_width image_offset image_spatial_skew image_sn image_trace_rms cal_shift cal_slope cal_curve cal_width cal_water cal_rms berv airmass'.split():
                        l=mat(m,k).ravel();h=mat(n,k).ravel()
                        for test,xx,yy in [('mean',pa+pb,l+h),('difference',pa-pb,l-h)]:
                            if np.std(yy)<1.e-9:continue
                            associations.append(dict(term=title,covariate=k,case=test,
                                   rho=np.corrcoef(xx,yy)[0,1],within=correlation(xx,yy,seasons)))
                stats.append(r)
            for k in range(len(T)):
                rec=raw[str(T[k]),'0'];rec['minutes_to_other']=1440.*(float(n[k]['bjd'])-float(m[k]['bjd']))
                for i in range(2):
                    key=raw[str(T[k]),str(i)]
                    if case=='wide' and method=='opt':
                        row=o[str(T[k]),case,method+'AB'[i]]
                        key.update({f:row[f] for f in ['rigid','vel','even','odd','sd_vel','sd_odd']})
                        for j,name in enumerate(['v','even','odd']):
                            key[name+'_free']=Q[:,k]@[x,y][i][p(j)]
    summary('cd_nod_differences',stats)
    summary('cd_nod_monitors',associations)
    summary('cd_nod_observations',list(raw.values()))
    summary('cd_nod_reductions',read(O/'results_full.csv'))
if __name__=='__main__':diagnostics()

