"""Matched nearest pairs and a host-favourable screen check at central fluxes."""
from optical import *

def check():
    paired=result('gi_epochs')
    raw=result('interpolation')
    stress=[];near=[];late=[]
    for n,(t0,z,D,ebv,_) in SN.items():
        x=paired[paired.name==n]
        a,b=[x.loc[(x.t-t).abs().idxmin()] for t in [245,610]]
        near.append(dict(name=n,a=a.t,b=b.t,ca=a.color,cb=b.color,change=b.color-a.color,
                         e=np.hypot(a.error,b.error)))
        for band in ['g','i']:
            v=visits(n,band);v=v[v.t>1300.]
            late.append(dict(name=n,band=band,N=len(v),min=v.f.min(),median=v.f.median(),max=v.f.max()))
        u=raw[(raw.name==n)&(raw.interval=='fixed')].pivot(index='t',columns='band',values='f_mJy')
        g0,g1=u.g.iloc[[0,-1]];i0,i1=u.i.iloc[[0,-1]]
        wins=visits(n,'g');wins=wins[wins.t>1300.]
        # Maximally blue contamination has zero i light. Its upper envelope
        # is taken as the median of very late g observations, plus examples.
        host=wins.f.median()
        for rv in (2.,3.1,5.):
            kg,kr,ki=extinction(PIV/(1+z),rv)
            for slope in (1/3,.6,1.5):
                def power(band):
                    v,W,l,r=interp(n,band,[245.,610.])
                    p=W@np.maximum(v.t.to_numpy(),1.)**(-slope)
                    return p[1]/p[0]
                pg=power('g');pi=power('i')
                # An i host only reduces the intrinsic i retention. It therefore
                # raises the necessary g host for a fixed extinction law.
                need=pg*(i1/i0/pi)**(kg/ki)
                assert 0<need<1
                req=(g1-need*g0)/(1-need)
                for hg in (0.,host,wins.f.max()):
                    rg=(g1-hg)/(g0-hg)
                    stress.append(dict(name=n,rv=rv,slope=slope,p_g=pg,p_i=pi,H_required_mJy=req,
                        H_over_late=req/host,H_g_mJy=hg,H_i_mJy=0.,dgi=-np.log(rg*i0/i1)/SCALE,
                        pred_dgi=-np.log(rg/pi/(rg/pg)**(ki/kg))/SCALE))
    print(save(near,'nearest_colours').round(4))
    print(save(late,'late_photometry').round(5))
    t=save(stress,'colour_hosts')
    print(t[(t.rv==3.1)&(t.slope==.6)].round(4).to_string(index=False))
if __name__=='__main__':check()
