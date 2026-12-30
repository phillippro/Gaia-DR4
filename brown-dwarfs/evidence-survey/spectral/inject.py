"""Flux response of the cross-season estimator to an added Doppler shift.
Move a modeled companion line pattern on the original pixels. Keep detector residuals,
wavelengths, uncertainties, atmospheric masks and observation times fixed. The generator
for each night is learned without that night. Also retrain the template on shifted data.
This tests conditional velocity response, not the atmosphere or the wavelength solution.
"""
from disjoint import load,prepare,template,measure,save,D,np
import chips
from collections import defaultdict
def experiments():
    yield 'original',0.,0.,np.zeros(len(chips.T))
    for p,ph in [(171.39,118.),(171.39,118.+171.39*.25),(182.625,118.),(113.,118.)]:
        a=2*np.pi*(chips.T-2460230.-ph)/p
        for sign in [1,-1]:
            yield ('plus' if sign==1 else 'minus'),p,ph,sign*.250*np.cos(a)
def lines(q,ref):
    x,y,w=q
    c=measure(q,ref)
    if c is None or not (.20<c[2]<2.):return None
    grid,S,N=ref
    v,e,b=c[:3]
    g=np.interp(x-v,grid,N,left=0.,right=0.)
    # Downweight edges where the out-of-night stellar spectrum is extrapolated.
    valid=np.clip((g-10.)/np.maximum(30.,np.median(N)*.10),0,1)
    def shifted(dv):
        if not dv:return q
        change=b*valid*(S(x-v-dv)-S(x-v))
        return x,y+change,w
    return shifted
def go():
    d,cal,obs=load();s=chips.s;valid=chips.valid;names=list(experiments())
    rows=[];segments=[];stat=[];qout=defaultdict(list)
    for h in range(21):
        spectra=[prepare(a,z['bary'],.9) for a,z in zip(obs[:,h],d)]
        def tr(ss,train,exc=-1):
            use=[q for i,q in enumerate(ss) if s[i]==train and q and valid[i] and i!=exc]
            if len(use)>=5:return template(use)
        generators={}
        for i,u in enumerate(spectra):
            if u is None or not valid[i]:continue
            ref=tr(spectra,s[i] if s[i] in (1,2) else 2,i)
            if ref:generators[i]=lines(u,ref)
        # Compare real extraction and shifted extraction on exactly the same segments.
        for a,(name,p,phase,dv) in enumerate(names):
            ss=[generators[i](dv[i]) if generators.get(i) else q for i,q in enumerate(spectra)]
            refs={j:tr(ss,j) for j in (1,2)}
            for i,u in enumerate(ss):
                train=2 if s[i]==1 else 1
                if not (u and valid[i] and refs[train]):continue
                y=measure(u,refs[train])
                if y is None:continue
                z=dict(index=i,h=h,template=train,shift=y[0],shift_err=y[1],amp=y[2],cal_se=float(cal[h,i]['shift_se']),
                       generated=int(bool(generators.get(i))))
                qout[a].append(z)
        print(h,len(qout[0]),flush=True)
    # Intersection avoids step changes in weights. Recompute weights in a separate trial.
    def eligible(q):return .35<q['amp']<1.8 and q['cal_se']<.7 and q['shift_err']<2
    good=set.intersection(*[{(q['index'],q['h']) for q in a if eligible(q) and q['generated']} for a in qout.values()])
    base={(r['index'],r['h']):r for r in qout[0]}
    for idx,values in qout.items():
        for v in values:
            if (v['index'],v['h']) in good:
                segments.append(dict(experiment=idx,**v))
    assert len(good)>240
    for tag,allow in [('all',range(21))]+[('det%d'%(k+1),range(k,21,3)) for k in range(3)]:
        results={}
        for idx,(name,p,phase,dv) in enumerate(names):
            subset=[]
            for v in qout[idx]:
                key=v['index'],v['h']
                if key in good:subset.append(dict(base[key],shift=v['shift']))
            y,e,n,z=chips.reduce(subset,.7,allow,True).T
            results[idx]=(y,e,n)
            for i in np.flatnonzero(chips.common):
                rows.append(dict(subset=tag,index=i,date=d[i]['date'],experiment=idx,sign=name,p=p,phase=phase,
                   injected_m_s=1000*dv[i],y=y[i],formal=e[i],n=int(n[i])))
        for a in [1,3,5,7]:
            name,p,phase,dv=names[a]
            u=(results[a][0]-results[a+1][0])*.5;raw=results[0][0]
            b=(results[a][0]+results[a+1][0])*.5-raw
            sel=chips.common&np.isfinite(u+raw+b)
            st=s[sel];N=np.column_stack([np.ones(sel.sum()),st==1])
            t=chips.T[sel];wt=1./np.hypot(results[0][1][sel],60.)
            theta=2*np.pi*(t-2460230.-phase)/p
            X=np.c_[N,np.cos(theta),np.sin(theta)]
            beta,chi,r=chips.regress(u[sel],wt,X)
            basecoef,_,_=chips.regress(raw[sel],wt,X)
            direct,_,diff=chips.regress(u[sel],wt,np.c_[N,dv[sel]*1000.])
            stat.append(dict(subset=tag,p=p,phase=phase,n=len(t),segments=int(results[0][2][sel].sum()),injected_K=250.,
                response=direct[-1],K_cos=beta[-2],K_sin=beta[-1],K=np.linalg.norm(beta[-2:]),
                phase_lag=np.arctan2(*beta[-2:][::-1])*p/(2*np.pi),
                residual_rms=np.mean(diff**2)**.5,even_rms=np.mean(b[sel]**2)**.5,
                baseline_K=np.linalg.norm(basecoef[-2:])))
    save('injected_segments.csv',segments);save('injected_epochs.csv',rows);save('injected_response.csv',stat)
    print(len(good),len(rows),len(stat))
if __name__=='__main__':go()

