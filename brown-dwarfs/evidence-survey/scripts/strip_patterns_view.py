"""Audit nonnegative surface fits, injections and unused spectral coordinates.
All fitted patterns are retrospective counterexamples. No independent
discovery significance is assigned to the held-out spectral coordinates.
"""
from strip_recovery_view import *
from pathlib import Path
P=D/'patterns'
SOURCES=['emp','external','soft','hard','limb0','limb9','vs8','vs11']
MASKS=['full','red','blue','noblue','nored','wide']
KEEP={'rigid_odd':[0,7],'plus_T':[0,7,2],'five':[1,2,3,4,7],'all':[1,2,3,4,5,6,7]}
def fromfiles(path,key):return [t for p in sorted(path.glob(key+'_*.csv'))for t in rd(p)]
@lru_cache(None)
def baseline(mask):
    v=rd(G/f'series_{MASKS.index(mask):02d}.csv')
    rows=by(v,'tag')
    base=rows['base',]
    t=f(base,'bjd');g=f(base,'demeaned')
    Y=np.stack([vec(x)for x in base])
    responses={}
    for k,x in rows.items():
        assert len(x)==22 and np.all(f(x,'bjd')==t)
        name=k[0]
        if not name.startswith('p'):continue
        opposite=rows['n'+name[1:],]
        responses[name[1:]]=np.stack([vec(a)-vec(b)for a,b in zip(x,opposite)])*.5
    return t,g,Y,responses
def loadwaves(path):
    x=fromfiles(path,'coordinates');v=fromfiles(path,'waves')
    assert len(v)==22*len(x)
    unique(x,'name mask');unique(v,'name mask bjd')
    d=by(v,'name mask')
    B={}
    for r in x:
        name=r['name'];m=r['mask']
        q=d[name,m];t,g,Y,resp=baseline(m);h=g/(g@g)
        assert np.all(f(q,'bjd')==t)
        w=np.stack([vec(a)for a in q])
        assert max(abs(h@w-vec(r)))<1.e-5
        B[m,name]=w
    return x,B
def input_checks(path,number):
    rows=fromfiles(path,'input')
    unique(rows,'h tag')
    assert len(rows)==number*2*15,(path,number,len(rows))
    for label,q in grouped(rows,'tag'):
        assert sum(n(r,'pixels')for r in q)==562376 and len(q)==15
    for k,e in dict(max_dv=.00015,max_sd=2.3,transfer=.001,max_gray=1.,max_thermal=1.,max_rv_step=.20,covariance_error=5.e-7).items():
        check(rows,k,e)
    return rows
def project(Y,w,sub):
    keep=np.ones(len(Y),bool)
    if sub=='no_low':keep[np.argsort(w)[:4]]=False
    if sub.startswith('drop'):keep[int(sub[4:])]=False
    X=np.stack([np.ones_like(w),w]).T[keep];H=np.linalg.pinv(X)
    h=np.zeros(len(w));h[keep]=H[-1]
    R=Y[keep]-X@(H@Y[keep]);lev=(X@H).diagonal()
    hc=R*H[-1,:,None]/(1.-lev)[:,None]
    return h,h@Y,R.T@R*(h@h)/(len(X)-2),hc.T@hc
@lru_cache(None)
def raw(mode):
    if mode=='emp':return {}
    path=D/'strips'/mode
    v=input_checks(path,8)
    x,Q=loadwaves(path)
    assert len(x)==48
    return Q
@lru_cache(None)
def at(mode,mask,sub='full'):
    t,g,Y,resp=baseline(mask)
    h,b,C,J=project(Y,g,sub)
    def read(name):return resp[name]if mode=='emp'else raw(mode)[mask,name]
    R=np.stack([h@read('gray'+str(i))/GRAY for i in range(4)]).T
    L=np.stack([h@read('thermal'+str(i))/HOT for i in range(4)]).T
    return h,b,C,J,h@resp['move']/VEL,R,L
def coeff(r,s):
    return np.array([n(r,s+str(j))for j in range(4)])
def verify_matrix(row):
    r=row
    h,y,C,S,u,G,T=at(r['source'],r['mask'],r['subset'])
    a=coeff(r,'g');b=coeff(r,'c');v=n(r,'K')
    fit=u*v+G@a+T@b
    d=y-fit
    assert max(abs(d-vec(r,['diff_'+k for k in KEYS])))<1.e-5*(1.+max(abs(d)))
    eq(max(abs(a)+abs(b)),n(r,'peak'))
    eq(n(r,'peak')*n(r,'peakphase'),n(r,'worst'))
    j=KEEP[r['channels']];U=C[j][:,j];q=d[j]
    if 'loss'in r:
        eq(q@np.linalg.solve(U,q),n(r,'loss'))
        assert n(r,'worst')<=n(r,'limit')+1.e-7 and n(r,'gap')<1.e-5*(1.+n(r,'loss'))
    else:
        assert n(r,'dual')<1.e-4*(1.+n(r,'peak')) and n(r,'check')<1.e-4*(1.+n(r,'peak'))
        assert max(abs(q))<1.e-4*(1.+n(r,'peak'))
def contrast(r,k,z):
    # Conditional on the active signs of the minimum-contrast problem
    # derive the other predicted channels from only the selected ones.
    h,y,C,J,u,G,T=at(k,'full')
    idx=KEEP[r['channels']]
    if r['mode']=='patch':
        A=.5*np.c_[G+T,G-T]
        g=coeff(r,'g');a=coeff(r,'c')
        x=np.r_[g+a,g-a]
    else:
        A=G;x=coeff(r,'g')
    q=n(r,'peak')
    uses=np.abs(x)>q*(1.-1.e-6)
    assert sum(~uses)==len(idx)-1,(r['name'],x)
    R=np.column_stack((A[:,uses]@np.sign(x[uses]),A[:,~uses]))
    B=R@np.linalg.inv(R[idx])
    L=np.eye(len(y))-B@np.eye(len(y))[idx]
    b=y-u*n(r,'K');d=L@b
    assert max(abs(d-vec(r,['diff_'+v for v in KEYS])))<1.e-5
    rest=np.array([i for i in range(1,8)if i not in idx and i!=1])
    # Restrict to quantities neither fitted nor a second velocity.
    # Linear variance propagation includes covariance of fitted and
    # omitted channels. The choice of active set is not marginalized.
    for i in rest:
        l=L[i]
        s=np.sqrt(l@C@l);se=np.sqrt(l@J@l)
        z.append(dict(source=k,name=r['name'],quantity=KEYS[i],observed=y[i],
            predicted=y[i]-d[i],difference=d[i],sd=s,hc=se,z=d[i]/s,robust=d[i]/se))
def reduce_end(source,checks):
    path=P/'end'/source
    sel=rd(path/'selected.csv');d={r['name']:r for r in sel}
    assert len(sel)==len(d)==[20,4,8,8,8,8,5,8][SOURCES.index(source)]
    v=input_checks(path,len(d))
    x,Q=loadwaves(path);assert len(x)==6*len(d)
    for r in sel:
        assert n(r,'worst')<1.
        if r['method']=='exact':contrast(r,source,checks['held'])
        checks['maps'].append(r)
    for row in x:
        name=row['name'];mask=row['mask'];r=d[name]
        a=coeff(r,'g');b=coeff(r,'c');vel=n(r,'K')
        t,g,Y,resp=baseline(mask)
        w=Q[mask,name]
        for subset in ['full']+(['no_low']+['drop%d'%j for j in range(22)]if mask=='full'and r['method']=='exact'else []):
            h,y,C,J,u,G,T=at(source,mask,subset)
            pred=u*vel+G@a+T@b
            got=h@w;loss=y-got
            j=KEEP[r['channels']]
            def val(i):
                q=loss[i]
                return q@np.linalg.solve(C[i][:,i],q)
            rec=dict(source=source,mask=mask,subset=subset,name=name,motion=r['motion'],channels=r['channels'],
                K=vel,worst=r['worst'],fit_loss=val(j),all_loss=val(KEEP['all']))
            # Include both sign responses to isolate nonlinear effects.
            for i,key in enumerate(KEYS):
                rec.update({key:got[i],key+'_zero':y[i],key+'_linear':pred[i],key+'_sd':np.sqrt(C[i,i]),
                            key+'_hc':np.sqrt(J[i,i]),key+'_res':loss[i]})
                if subset=='full':rec[key+'_bend']=n(row,key+'_center')-y[i]
            checks['replay'].append(rec)
        if mask=='full':
            e=[t for t in v if t['name']==name]
            assert len(e)==30 and n(r,'worst')>=max(n(t,'max_gray')for t in e)-.00001
            checks['replay_check'].append(dict(source=source,name=name,
                **{s:max(abs(n(t,s))for t in e)for s in 'max_gray max_thermal max_dv max_sd transfer reg_change flux_rms'.split()}))
def test(full):
    checks=defaultdict(list)
    for k in SOURCES:
        m=P/k
        for kind in ['exact','limited']:
            w=rd(m/(kind+'.csv'))
            unique(w,'mask subset channels mode motion'+(' limit'if kind=='limited'else''))
            for r in w:
                assert r['source']==k
                verify_matrix(r)
                if r['mask']=='full'and r['subset']=='full':checks[kind].append(r)
                if r['mode']=='patch'and (r['channels']=='all'and r.get('limit')in('0.5','0.999')
                    or r['channels']=='plus_T'and kind=='exact')and r['motion']in('no','published'):
                    checks['stability'].append(dict(method=kind,**r))
        if full or k=='emp':reduce_end(k,checks)
    for name,z in checks.items():
        output('cd_pattern_'+name,z)
if __name__=='__main__':test('--part'not in sys.argv)
