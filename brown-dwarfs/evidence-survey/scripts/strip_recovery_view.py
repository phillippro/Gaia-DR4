"""End-to-end shift, brightness and temperature controls for CD−35 B.
Use the same line measurement on all the injections. Opposite signs
cancel the data to first order. Recover a measured response rather
than assuming a light centroid is the apparent Doppler shift.
"""
from strip_view import *
from scipy.optimize import linprog
import sys
from functools import lru_cache
G=D/'insert'
KEYS='rigid common temperature strength wavelength intensity even odd'.split()
GLS=[k+'_gls'for k in KEYS[2:5]]+[k+'_free'for k in KEYS[1:]]
VEL=318.47871344493217
GRAY=VEL/3829.189139760477
HOT=GRAY/.29926641721131625
def vec(x,ks=KEYS):return np.array([n(x,k)for k in ks])
def obs():
    z=[]
    for file in sorted(G.glob('input_*.csv')):z+=rd(file)
    assert len(z)==945
    unique(z,'h tag')
    for key,v in dict(max_dv=.00015,max_sd=2.3,transfer=.001,max_rv_step=.20,
                      covariance_error=5.e-7,max_gray=1.,max_thermal=1.).items():check(z,key,v)
    tags=set()
    rows=[]
    tests=by(z,'h tag')
    for file in sorted(G.glob('test_*.csv')):
        for r in rd(file):
            b=tests[r['h'],r['tag']][0]
            for k in ['flux_rms','registration','shift','gray','thermal']:eq(n(r,k),n(b,k))
    for lab,xx in grouped(z,'tag'):
        assert len(xx)==15 and sum(n(x,'pixels')for x in xx)==562376
        a=xx[0];tags.add(a['tag'])
        info=dict(**lab,name=a['name'],source=a['source'],sign=a['sign'])
        for k in ['shift','gray','thermal','max_gray','max_thermal','reg_change','flux_rms','max_dv','max_sd','transfer']:
            v=f(xx,k)
            info.update({k:np.mean(v),k+'_min':v.min(),k+'_max':v.max()})
        rows.append(info)
    output('cd_surface_inputs',rows)
    assert len(tags)==63
    return tags
def collect(tags):
    sizes=[63]*6+[7]*15
    rows=[];angles=[];Q=[]
    for j,count in enumerate(sizes):
        u,v,c=[rd(G/f'{key}_{j:02d}.csv')for key in ('vector','series','covariance')]
        assert len(u)==count and len(v)==count*22 and len(c)==7
        unique(u,'tag');unique(v,'tag bjd');unique(c,'column')
        check(u,'check',1.e-6)
        mask=u[0]['mask']
        X=by(v,'tag')
        assert {k[0]for k in X}==(tags if count==63 else set('base pmove nmove pgray ngray pthermal nthermal'.split()))
        assert [r['column']for r in c]==KEYS[1:]
        cov=np.array([vec(t,KEYS[1:])for t in c])
        assert np.linalg.eigvalsh(cov)[0]>0.
        for a in u:
            x=X[a['tag'],]
            assert all(q['mask']==mask for q in x) and len(x)==22
            B=np.array([vec(t)for t in x])
            g=f(x,'demeaned')
            assert np.max(abs(B.mean(0)))<1.e-6 and abs(np.sum(g))<1.e-6
            assert np.max(abs(vec(a)-(g@B)/(g@g)))<1.e-5
            if a['tag']=='base':angles+=x
        T={s['tag']:vec(s,KEYS+GLS)for s in u}
        y=T['base']
        for tag in sorted(T):
            if tag[0]!='p':continue
            h=T['n'+tag[1:]]
            L=.5*(T[tag]-h)
            bend=.5*(T[tag]+h)-y
            rec=dict(mask=mask,experiment=tag[1:],**dict(zip(KEYS+GLS,L)))
            for i,k in enumerate(KEYS+GLS):
                rec[k+'_zero']=y[i];rec[k+'_curvature']=bend[i]
            rows.append(rec)
        if not j:
            # Compare the velocity perturbation recovered here to
            # the earlier colour control from a separate job.
            q=rd(S/'spectral/profiles/colors/changes.csv')
            for a in q:
                if a['perturb']!='velocity':continue
                b=T['pmove'if n(a,'sign')>0 else'nmove']
                for i,k in enumerate(GLS):
                    eq(b[len(KEYS)+i],n(a,k.replace('_gls','')))
        Q.append((mask,u,X,cov))
    unique(rows,'mask experiment');unique(angles,'mask bjd')
    output('cd_surface_steps',rows)
    output('cd_surface_observed',angles)
    return Q
def projections(t,w,menu,mask):
    low=np.argsort(w)[:4]
    epochs=rd(S/'spectral/epochs.csv')
    times=f(epochs,'bjd')
    h=[epochs[np.argmin(abs(times-v))]for v in t]
    assert np.max(abs(f(h,'bjd')-t))<1.e-6
    for lab in menu:
        keep=np.ones(len(t),bool)
        P=[np.ones(len(t))]
        if lab=='no_low':keep[low]=False
        if lab.startswith('drop'):keep[int(lab[4:])]=False
        if lab.startswith('no_season'):keep=f(h,'season')!=int(lab[-1])
        if lab=='annual':P.extend([np.sin(t*2.*pi/365.25),np.cos(t*2.*pi/365.25)])
        if lab in ('atmosphere','profile','all'):
            keys={'atmosphere':'BERV water','profile':'width line_rms wave_slope',
                  'all':'width line_rms wave_slope water BERV airmass wave_shift'}[lab]
            for k in keys.split():
                v=f(h,k);P.append((v-v.mean())/v.std())
        Z=np.array(P+[w]).T[keep]
        assert np.linalg.matrix_rank(Z)==Z.shape[1]
        H=np.linalg.pinv(Z)
        yield lab,keep,Z,H
def joint(mask,u,X,cov,checks):
    Y={k[0]:np.stack([vec(v)for v in xx])for k,xx in X.items()}
    t=f(X['base',],'bjd');w=f(X['base',],'demeaned')
    base=Y['base'];modes=['full','no_low']
    if mask=='full':
        modes+=['annual','atmosphere','profile','all']+['drop%d'%j for j in range(22)]+['no_season%d'%j for j in range(1,4)]
    for lab,keep,Z,H in projections(t,w,modes,mask):
        y=base[keep]
        h=H[-1];b=h@y
        R=y-Z@(H@y);nu=len(y)-len(H)
        lev=(Z@H).diagonal()
        HC=R*h[:,None]/(1.-lev)[:,None]
        V=R.T@R*(h@h)/nu
        sd=np.sqrt(np.diag(V))
        assert np.linalg.eigvalsh(V).min()>0.
        tag=dict(mask=mask,subset=lab,n=len(y),dof=nu,max_leverage=max(lev))
        deriv={k[1:]:.5*h@(a[keep]-Y['n'+k[1:]][keep])for k,a in Y.items()if k[0]=='p'}
        for j,k in enumerate(KEYS):
            checks['data'].append(dict(**tag,quantity=k,mu=b[j],sd=sd[j],hc3=np.linalg.norm(HC[:,j]),
                      formal=np.sqrt(cov[j-1,j-1])if j and lab=='full'else''))
        # Contrast the sign and size of the *observable* shape given
        # the same measured positive rigid shift. These are not
        # independent samples from the discovery experiment.
        for name,d in deriv.items():
            if (mask!='full'or lab!='full')and name not in ('move','gray','thermal','external_gray','external_thermal'):continue
            if abs(d[0])<.01:continue
            for j in [2,7]:
                r=d[j]/d[0];L=np.eye(8)[j]-np.eye(8)[0]*r
                res=L@b;se=np.sqrt(L@V@L)
                checks['residual'].append(dict(**tag,experiment=name,quantity=KEYS[j],observed=b[j],predicted=r*b[0],
                    rigid=b[0],recovered=d[0],ratio=r,diff=res,se=se,hc3=np.linalg.norm(HC@L),t=res/se))
        if mask=='full' and lab=='full':
            for name in ['gray','thermal']:
                for trial,factor in [('sum',1.),('half',.5),('two',2.),('mixed',1.)]:
                    part=deriv[name]*factor
                    if trial=='mixed':part-=deriv['move']
                    actual=sum(deriv[name+str(i)]for i in range(4))if trial=='sum'else deriv[name+'_'+trial]
                    for j,k in enumerate(KEYS):
                        checks['linearity'].append(dict(experiment=name,trial=trial,quantity=k,
                              expected=part[j],measured=actual[j],difference=actual[j]-part[j],error_sd=(actual[j]-part[j])/sd[j]))
        yield tag,b,V,deriv

@lru_cache(None)
def support(nu):
    a=np.linspace(0.,pi,1024,endpoint=False)
    z=np.c_[np.cos(a),np.sin(a)]
    # Joint confidence ellipse in two channels, conditional on the
    # chosen clock, response and iid Gaussian nights.
    return z,np.sqrt(Fd.isf(.05,2,nu-1)*2*nu/(nu-1)),Td.isf(.025,nu)
def geometry(tag,b,V,deriv,checks):
    if 'gray0'not in deriv:return
    if tag['mask']!='full'and tag['subset']!='full':return
    A=np.stack([deriv['gray'+str(j)]/GRAY for j in range(4)]).T
    C=np.stack([deriv['thermal'+str(j)]/HOT for j in range(4)]).T
    motion=deriv['move']/VEL
    Z,S,T=support(tag['dof'])
    for col in [2,7]:
        ix=[0,col];mu=b[ix];D=V[ix][:,ix]
        a=np.array([-motion[col],motion[0]])
        a/=np.linalg.norm(a)
        for kind,M in [('gray',A),('thermal',C),('both',np.c_[A,C])]:
            P=M[ix]
            # The response region of a bounded box is a zonotope.
            # Each measured direction gives a necessary condition
            # for fitting its centre or reaching its error ellipse.
            # Add all face normals for the exact central minimum.
            perp=P[::-1].T*np.array([-1.,1.])
            Q=np.vstack([Z,perp/np.linalg.norm(perp,axis=1)[:,None]])
            ha=np.sum(abs(Q@P),axis=1)
            ba=abs(Q@mu);sa=np.sqrt(np.sum((Q@D)*Q,axis=1))
            floor=max(ba/ha)
            low=max(0.,max((ba-S*sa)/ha))
            q=abs(a@mu);d=np.sqrt(a@D@a);p=sum(abs(a@P))
            fixed=q/p;fixed_low=max(0.,(q-T*d)/p)
            assert low<=floor+1.e-8 and fixed<=floor+1.e-8
            if tag['mask']=='full' and tag['subset']=='full':
                # Independent primal LP for the centre.
                ncol=P.shape[1]
                H=np.vstack([np.eye(ncol),-np.eye(ncol)])
                r=linprog(np.r_[np.zeros(ncol),1.],A_ub=np.c_[H,-np.ones(2*ncol)],b_ub=np.zeros(2*ncol),
                      A_eq=np.c_[P,np.zeros(2)],b_eq=mu,bounds=(None,None),method='highs',options={'threads':1})
                assert r.success;eq(floor,r.fun)
            checks['bounds'].append(dict(**tag,channels='rigid+'+KEYS[col],surface=kind,
                     min_box=floor,box_lower=low,free_shift=fixed,free_lower=fixed_low,
                     true_motion=motion[0],true_shape=motion[col]))
def analysis(tag,b,V,deriv,checks):
    geometry(tag,b,V,deriv,checks)
    for idx,name in [([0,7],'shape'),([0,7,2],'shape_T'),([1,2,3,4,7],'lines'),(list(range(1,8)),'complete')]:
        if tag['subset']!='full' and name not in ['shape_T','complete']:continue
        y=b[idx]
        W=np.linalg.inv(np.linalg.cholesky(V[idx][:,idx]))
        u=W@y
        m=W@deriv['move'][idx]/VEL
        sources=['gray','thermal','external_gray','external_thermal']
        if tag['mask']=='full' and tag['subset']=='full':
            sources+=[x for x in deriv if x.split('_')[-1]in ['gray','thermal']and x not in sources]
        for source in ['none']+sources:
            if source!='none'and source not in deriv:continue
            M=np.zeros((len(u),0))
            if source!='none':M=(W@deriv[source][idx])[:,None]/(GRAY if source.endswith('gray')else HOT)
            nu=tag['dof'];A=np.column_stack([m,M]);H=np.linalg.pinv(A)
            z=H@u
            ds=u-A@z;chi=ds@ds
            f0=np.linalg.lstsq(M,u,rcond=None)[0];null=u-M@f0
            df=len(y)-len(z)
            se=np.linalg.norm(H[0])*np.sqrt((nu+chi)/(nu-df))
            eq((z[0]/se)**2,((null@null)-chi)*(nu-df)/(nu+chi))
            checks['diagnostic'].append(dict(**tag,channels=name,surface=source,
                      amplitude=z[0],error=se,beta=z[1]if len(z)>1 else 0.,beta0=f0[0]if len(z)>1 else 0.,
                      speed_df=nu-df,loss=chi,null=null@null,resid_df=df))
def main():
    q=collect(obs())
    checks=defaultdict(list)
    for group in q:
        for r in joint(*group,checks):analysis(*r,checks)
    for name,v in checks.items():output('cd_surface_'+name,v)
if __name__=='__main__':main()
