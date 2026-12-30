// A possible instrumental drift is independent of sky motion. Retain
// the free zero point and marginalize a Gaussian drift per instrument.
// Optional HD 89744 C slope test uses only AFOE. Velocities in km/s.
#include "planetary.cpp"
extern "C" double ps_drift(const pairs::Joint* s,const double* p,int h,double* o){
    double logp=ps_planet(s,p,h,o);
    if(logp<=-1e80)return logp;
    int j=s->nzero-1;
    double sd=p[88]*.001,add=0.;
    if(j<1 || j>=9 || !(sd>=0))return pairs::bad;
    double epoch=s->rv.back().t,jitter=p[49+j];
    two::Signal b(p+80), c(p+14);
    double wt=0.,tx=0.,ty=0.,xx=0.,xy=0.,cc=0.,yx=0.,yy=0.;
    for(auto& r:s->rv)if(r.group==j){
        double w=1./(r.s*r.s+jitter*jitter);
        double x=(r.t-epoch)/two::Y,u=r.y-two::KV*b.speed(r.t);
        double k=((h&1)&&p[87]!=2)?two::KV*c.speed(r.t):0.;
        double y=u-k;
        wt+=w;tx+=w*x;ty+=w*y;xx+=w*x*x;xy+=w*x*y;
        cc+=w*k;yx+=w*x*k;yy+=w*y*y;
    }
    if(!(wt>0))return pairs::bad;
    double H=xx-tx*tx/wt,G=xy-tx*ty/wt,T=1.+sd*sd*H;
    if(!(H>0))return pairs::bad;
    add=.5*(sd*sd*G*G/T-std::log(T));
    double d=sd*sd*G/T;
    o[90]=add;
    o[91]=1000.*d;
    o[92]=1000.*sd/std::sqrt(T);
    o[93]=1000.*G/H;
    o[94]=1000.*(yx-tx*cc/wt)/H;
    o[95]=1000./std::sqrt(H);
    o[96]=yy-ty*ty/wt;
    o[52+j]=(ty-tx*d)/wt;
    o[9]+=add;
    return logp+add;
}
