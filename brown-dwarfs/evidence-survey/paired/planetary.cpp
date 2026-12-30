// Extend the verified wide-pair solver by adding HD 89744 b in all
// hypotheses. Optional c and an optional satellite are then precisely the
// original solver's A and B channels. No estimated orbit is subtracted.
#include "model.cpp"
extern "C" double ps_planet(const pairs::Joint* fixed,const double* p,int h,double* o){
    if(fixed->layout==11 || fixed->ni!=0 || fixed->ng+fixed->nr<=0)return pairs::bad;
    pairs::Joint s=*fixed;
    two::Signal b(p+80);
    // A reflex in au. The fitted parallax column converts to mas.
    for(auto& r:s.obs)if(r.b<.5)r.pf+=b.sky(r.t,r.e,r.n);
    for(auto& r:s.rv)r.y-=two::KV*b.speed(r.t);
    if(h&1){
        // Diagnostic only. In mode 1 the additional planet affects
        // A velocities only. In mode 2 it affects A astrometry only.
        int opt=int(p[87]);
        if(opt!=0){
            two::Signal c(p+14);
            if(opt==1)for(auto& r:s.obs)if(r.b<.5)r.pf-=c.sky(r.t,r.e,r.n);
            if(opt==2)for(auto& r:s.rv)r.y+=two::KV*c.speed(r.t);
        }
    }
    return ps_eval(&s,p,h,o);
}
