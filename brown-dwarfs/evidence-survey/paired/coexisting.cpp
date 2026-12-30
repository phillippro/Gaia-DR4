// Two A planets common to all four hypotheses. A third kinematic
// component can then be placed at either host, or one more at each.
// The same stellar parallax scales both reflex vectors.
#include "planetary.cpp"
extern "C" double ps_withc(const pairs::Joint* fixed,const double* p,int h,double* o){
    if(fixed->layout==11 || fixed->ni!=0 || fixed->ng+fixed->nr<=0 || int(p[87]))return pairs::bad;
    pairs::Joint s=*fixed;
    two::Signal c(p+88);
    for(auto& r:s.obs)if(r.b<.5)r.pf+=c.sky(r.t,r.e,r.n);
    for(auto& r:s.rv)r.y-=two::KV*c.speed(r.t);
    return ps_planet(&s,p,h,o);
}
