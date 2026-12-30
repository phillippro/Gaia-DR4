from measure import *
def extra(t,a,total,plx,star):
    p,m,e,i,O,w,f=a
    P=np.exp(p);frac=np.exp(m)/(total*M) if star else np.exp(m)
    r=frac*(total*(P/Y)**2)**(1./3.)
    nt=TAU/P*t+f
    u=nt+e*np.sin(nt)
    for _ in range(15):u-=(u-e*np.sin(u)-nt)/(1.-e*np.cos(u))
    X=np.cos(u)-e;Yp=np.sin(u)*(1.-e*e)**.5
    sa=X*np.cos(w)-Yp*np.sin(w);sb=X*np.sin(w)+Yp*np.cos(w)
    re=r*plx*(sa*np.sin(O)+i*sb*np.cos(O))
    rn=r*plx*(sa*np.cos(O)-i*sb*np.sin(O))
    vv=r*TAU/P*AU/86400.*np.sqrt(1.-i*i)*(np.sqrt(1.-e*e)*np.cos(u)*np.cos(w)-np.sin(u)*np.sin(w))/(1.-e*np.cos(u))
    return re,rn,vv
def run():
    rng=np.random.default_rng(268154)
    rows=[]
    for k in keys:
        m=Short(k);d=m.d;cat=m.cat
        legacy=np.nan;pos=np.nan
        if not m.gq:
            z=m.evaluate(np.atleast_2d(d['xold']),'',2)[0][0]
            pos=np.max(abs(z-d['yold']))
            P,_=proj(m.covariance([0.,0.,0.,d['j0']],True),m.H)
            legacy=np.linalg.norm(P@(z-m.y))**2-d['chiold']
            assert pos<1.e-5 and abs(legacy)<2.e-5,(pos,legacy)
        for h in hosts:
            a=np.exp(m.lo+.37*m.span)
            U=rng.random((512,m.dim(h)))
            x,meta,w,log,ld,out,P=m.draw(a,U,h,True)
            i=np.argmax(w)
            if not w[i]>-1.e95:raise ValueError((m.k,m.guess))
            Q=m.covariance(a)
            A=np.linalg.inv(Q)
            B=m.H.T@A@m.H
            G=A-A@m.H@np.linalg.inv(B)@m.H.T@A
            W=m.y-out[i]
            resid=W-m.H@np.linalg.solve(B,m.H.T@A@W)
            oldQ=resid@A@resid
            ww=np.linalg.norm(P@W)**2
            errld=.5*(np.linalg.slogdet(Q)[1]+np.linalg.slogdet(B)[1])-ld
            assert abs(oldQ-ww)<1.e-5 and abs(errld)<1.e-6
            y=m.evaluate(x[i:i+1,:10],'')[0][0]
            for j,t in enumerate(h):
                star=t=='A'
                args=x[i,10+7*j:17+7*j],x[i,6] if star else x[i,7]/M,x[i,8],star
                east,north,v=extra(m.t-d['tref'],*args)
                x2=east*m.e+north*m.u
                y[cat==0]+=x2[cat==0]
                if star:
                    y[cat==1]+=x2[cat==1]
                    al=(cat==2)|(cat==3);y[al]-=x2[al];y[cat==5]-=v[cat==5]
                else:y[cat==6]+=v[cat==6]
                if m.gq:y[-1]+=v[-1]-extra(d['lag'][-1]-d['tref'],*args)[-1]
            err=max(abs(out[i]-y))
            assert err<1.e-6,(k,h,err)
            row=dict(k=k,h=h or '0',legacy_chi=legacy,legacy_pred=pos,extra=err,chi=ww,delta_chi=ww-oldQ,delta_normalization=errld,valid=sum(w>-1.e90))
            print(row,flush=True)
            rows.append(row)
    write('verify',rows)
if __name__=='__main__':run()
