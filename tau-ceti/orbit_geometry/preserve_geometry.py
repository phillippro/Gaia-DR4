"""Explore the alternative target-level offset with the 385.2 d signal removed from its estimator."""
from offset_training import *
from preserve_point import direct
from refit_ccd import angles
from types import SimpleNamespace
def models(d):
    s=st.tau_star()
    F,D=preserve(s)
    L0=eg.operator(d,'base')
    A=eg.wave(d,eg.DAYS)[0]
    q=eg.read('preserve_scores').set_index('method')
    out={}
    for m,key in enumerate(st.METHODS):
        w=q.loc[key].fraction
        b=st.coefs(m,'visits')[0]
        r0,r1=(st.errors(t,s,b,m) for t in F)
        v=r0+w*(r1-r0)
        L=L0-w*(L0@np.ones(len(L0)))[:,None]*D
        eg.check(L@A,L0@A,1e-8)
        eg.check(eg.rms(v),q.loc[key].no_orbit)
        eg.check(eg.rms(v-L@(590.*A@eg.projected(48,60,311))),q.loc[key].reported)
        out[key]=SimpleNamespace(fraction=w,no_orbit=eg.rms(v),reported=q.loc[key].reported,response=v,L=L)
    return out
def main():
    d,c=eg.get()
    out=[]
    s=st.tau_star()
    for m,(key,q) in enumerate(models(d).items()):
        g=eg.Geometry(d,'base',custom=q.L)
        y=s.y[:,m]-s.corr(st.coefs(m,'visits')[0])
        for a in (590.,350.):
            b=eg.evaluate(g,q.response,a,[5.])[5.]
            for half in (0.,11.6):
                z=b[(b.days-eg.DAYS).abs()<=half+1.e-8]
                ex=z.loc[z.upper.idxmin()]
                v=eg.template(eg.wave(d,ex.days)[0],ex,a)
                eg.check(eg.rms(direct(s,m,y-v,s.X,q.fraction)),ex.upper)
                i,o,u=angles(SimpleNamespace(**dict(ex,alpha=a)))
                out.append(dict(method=key,fraction=q.fraction,alpha=a,K_limit=5,half_width=half,
                          no_orbit=q.no_orbit,lower=z.low.min() if half else z.fixed_low.min(),upper=ex.upper,
                          P=ex.days,K=ex.K_example,i_deg=i,node_deg=o,u_deg=u))
    eg.save('preserve_bounds',out)
    print(pd.DataFrame(out).round(5).to_string(index=False))
if __name__=='__main__':main()
