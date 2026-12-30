"""Two-band check using a temperature-independent bound on the Planck deficit.

The simultaneous result applies to any finite isolated set of point masses.
The asynchronous correction with a known t_E uses a point lens and a static
source within each pair. Without that assumption we report the short-timescale
change needed for at least one pair. The differences are retrospective.
"""
from thermal import *
from scipy.special import beta
from raw_ztf import CHECK
from functools import lru_cache
from scipy.optimize import brentq

MW=.0115
D43=2*np.pi*beta(2/3,2/3)
def check_order(xg,qg,xr,qr):
    """Certify frequency ordering using the two weights in their overlap.

    Each q includes the AB weight, transmission and nu^2. In the overlap,
    CDF_g(lambda) - CDF_r(lambda) >= 1 - (red tail of g) - (blue tail of r).
    Outside it the sign follows from support. This avoids subtracting CDFs
    that may agree to machine precision at either end of the spectra.
    """
    for x,q in [(xg,qg),(xr,qr)]:
        if not (np.all(np.diff(x)>0) and np.all(q>=0) and q.sum()>0):
            raise ValueError('Need nonnegative spectra and increasing wavelength')
    lo=xr[qr>0].min()
    hi=xg[qg>0].max()
    tail_g=qg[xg>=lo].sum()/qg.sum()
    tail_r=qr[xr<=hi].sum()/qr.sum()
    if not tail_g+tail_r<1:
        raise ValueError('Cannot certify g bluer than r for these family weights')
    return dict(lo_nm=lo,hi_nm=hi,red_g=tail_g,blue_r=tail_r,
                cdf_margin=1.-tail_g-tail_r)

def response_checks():
    """Repeat the order proof and limiting color with the original SVO filters."""
    from astropy.io import votable
    raw=[]
    for band in 'gr':
        tab=votable.parse(str(DATA/'filters'/('ztf_'+band+'.xml'))).get_first_table().to_table()
        x=np.asarray(tab['Wavelength'])/10.
        y=np.asarray(tab['Transmission'])
        # Trapezoidal weights for d ln lambda.
        w=.5*(np.diff(x,prepend=x[0])+np.diff(x,append=x[-1]))*y/x
        raw.append((x,w/w.sum()))
    result=[]
    for name,spectra in [('grid',[(wave,w) for w in W[1:3]]),('SVO',raw)]:
        for host,mw in [(0.,0.)]+[(v,MW) for v in np.linspace(0.,.7,71)]:
            args=[];den=[];num=[]
            for x,w in spectra:
                nu=C/(x*1.e-7)
                q=w*nu**2*atten(x,mw)*atten(x/(1+Z),host)
                args.extend([x,q])
                den.append(q.sum())
                num.append(q@nu)
            info=check_order(*args)
            eta=den[1]/den[0]
            bound=(eta*num[0]-num[1])*H/C**2*2*np.pi*(radius()/DA)**2*1.e29
            e,dr,dg=coeff(host,mw)
            assert abs(eta/e-1.)<.001 and abs(bound/(dg-dr)-1.)<.001
            result.append(dict(grid=name,host=host,mw=mw,**info,
                               eta=eta,upper=bound,unordered_upper=dr+dg if name=='grid' else '',
                               eta_frac=eta/e-1.,upper_frac=bound/(dg-dr)-1.))
    write('response_order.csv',result)
    return result

@lru_cache(None)
def coeff(host=0.,mw=MW):
    tau=atten(wave/(1+Z),host)*atten(wave,mw)
    # The ordered frequencies yield the tighter difference of deficits.
    qg,qr=W[1:3]*(tau*NU**2)
    check_order(wave,qg,wave,qr)
    dc=W[1:3]@(H*NU**3/C**2*tau)
    c=np.array([rj(b,host,mw) for b in 'gr'])
    eta=c[1]/c[0]
    f=dc*2*np.pi*(radius()/DA)**2*1.e29
    return eta,f[1],eta*f[0]
def pairs(ev,hours,field):
    # Disjoint pairs in the same field. Greedy by time separation, independent of flux.
    # Use fixed no-host, foreground-only weights for all extinction assumptions.
    eta=coeff()[0];B=ev.b;t=ev.t
    masks=[(t>=a)&(t<b) for a,b in [(-40,15),(40,52)]]
    loc=[];used=set()
    for good in masks:
        i=np.flatnonzero((B=='r')&good);j=np.flatnonzero((B=='g')&good)
        pp=[]
        for dt,x,y in sorted((abs(t[x]-t[y]),x,y) for x in i for y in j if field[x]==field[y]):
            if dt>hours/24:break
            if x in used or y in used:continue
            pp.append((x,y));used.update((x,y))
        loc.append(pp)
    x,y=np.array(loc[0]+loc[1]).T
    sign=masks[1][x]
    same=field[x]
    good=np.isin(same,np.intersect1d(same[sign],same[~sign]))
    x,y,sign,same=(a[good] for a in (x,y,sign,same))
    weight=(ev.e[x]**2+eta**2*ev.e[y]**2)**-1
    weight[sign]/=weight[sign].sum()
    for f in np.unique(same):
        ix=same==f
        weight[ix&~sign]*=-weight[ix&sign].sum()/weight[ix&~sign].sum()
        assert abs(weight[ix].sum())<1.e-12
    assert np.isclose(weight[sign].sum(),1.) and np.isclose(weight[~sign].sum(),-1.)
    assert len(np.unique(ev.ids[np.r_[x,y]]))==2*len(x)
    return x,y,weight
def comparison(ev,x,y,a,b):
    ids={v['id']:v for v in rows('reduction_forced.csv') if v['use']=='1'}
    star=next(v for v in rows('ps1_reference.csv') if v['objID']==CHECK)
    g,r=[float(star[k+'MeanPSFMag']) for k in 'gr']
    i=np.r_[x,y];u=np.r_[a,b]
    data=[ids[ev.ids[j]] for j in i]
    f,e,c=np.array([[float(v[k]) for v in data] for k in ['check_flux','check_err','clr']])
    ref=10**(-.4*(np.where(ev.b[i]=='r',r,g)-c*(g-r)-19))
    out={}
    for kind,coef in [('star_abs',np.ones_like(f)),('star_frac',ev.flux[i]/ref)]:
        out[kind]=u@(coef*(f-ref))*U
        out[kind+'_se']=np.linalg.norm(u*coef*e)*U
    return out
def color_model(c,host,mw=MW):
    eta,dr,dg=coeff(host,mw)
    diff=c['r']-eta*c['g']
    err=np.sqrt(c['var_r']+eta**2*c['var_g']-2*eta*c['cov_rg'])
    deficit=dg-dr # at each epoch 0 <= excess r - eta * excess g <= dg - dr
    v=dict(host=host,mw=mw,eta=eta,residual=diff,sigma=err,simultaneous_upper=deficit,unordered_upper=dr+dg,
          need_change_g=max(diff-deficit,0)/(2*eta),
          need_change_g_minus2err=max(diff-deficit-2*err,0)/(2*eta))
    for tE in [23.9,33.5]:
        add=maxF(1.e48,band='r',host=host,mw=mw)*(D43/J(4/3))**.75*c['weighted_sqrt_dt']/np.sqrt(tE)
        lab=str(tE).replace('.','p')
        v['cap_'+lab]=deficit+add
        v['Lmin_'+lab]=1.e48*(max(diff-deficit,0)/add)**4
        v['Lmin_minus2err_'+lab]=1.e48*(max(diff-2*err-deficit,0)/add)**4
    return v

def run():
    response_checks()
    record=[];pair_rows=[];reddening=[]
    for scene in ['base','difference','catalog','rapid','broad','color','prior']:
        ev=Event(scene)
        table={'catalog':'catalog','difference':'subtracted'}.get(scene,'forced')
        field=np.array([r['field'] for r in rows(table+'.csv')])
        eta=coeff()[0]
        for hours in [1.,.5,1.5,3.]:
            x,y,w=pairs(ev,hours,field)
            dt=abs(ev.t[x]-ev.t[y])
            a,b=np.zeros((2,len(ev.b)))
            a[x]=w;b[y]=w
            u=a-eta*b
            assert abs(u@ev.cal@u)<1.e-12
            C=ev.C*U**2
            c=dict(dataset=scene,hours=hours,n_ref=(w<0).sum(),n_peak=(w>0).sum(),
                   lag_peak_min=min(dt[w>0])*1440,lag_peak_max=max(dt[w>0])*1440,
                   lag_max_min=max(dt)*1440,weighted_sqrt_dt=abs(w)@np.sqrt(dt),
                   r=a@ev.flux*U,g=b@ev.flux*U,var_r=a@C@a,var_g=b@C@b,cov_rg=a@C@b,
                   measurement=np.sqrt(u@ev.noise@u)*U,continuum=np.sqrt(u@ev.gp@u)*U)
            v=color_model(c,0.)
            assert np.isclose(v['sigma']**2,u@C@u)
            rec=dict(**c,**v)
            rec['eta_equal']=c['r']/c['g']
            rec['host_equal']=brentq(lambda d:coeff(d)[0]-rec['eta_equal'],0.,1.5)
            if scene in ['base','rapid']:
                star=comparison(ev,x,y,w,-eta*w)
                for k in ['star_abs','star_frac']:
                    rec[k+'_corrected']=v['residual']-star[k]
                    rec[k+'_sigma']=np.hypot(v['sigma'],star[k+'_se'])
            record.append(rec)
            if hours==1.:
                for i,j,s in zip(x,y,w):
                    pair_rows.append(dict(dataset=scene,field=field[i],r_id=ev.ids[i],g_id=ev.ids[j],
                       r_day=ev.t[i],g_day=ev.t[j],minutes=(ev.t[i]-ev.t[j])*1440,weight=s,
                       r=ev.flux[i]*U,g=ev.flux[j]*U,
                       value=(ev.flux[i]-eta*ev.flux[j])*U,se=np.sqrt(ev.noise[i,i]+eta**2*ev.noise[j,j]-2*eta*ev.noise[i,j])*U))
                for host in np.linspace(0.,.7,71):
                    reddening.append(dict(dataset=scene,**color_model(c,host)))
                reddening.append(dict(dataset=scene,**color_model(c,0.,0.)))
    write('paired.csv',record)
    write('color_pairs.csv',pair_rows)
    write('color_screen.csv',reddening)
    print('paired',record[0],flush=True)

if __name__=='__main__':run()
