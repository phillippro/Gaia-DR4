// Long inner binary of B, plus optional independent short orbits around
// A and/or Ba. Sky positions have their own light fractions. An AU of
// displacement multiplies the common parallax just as in paired/model.cpp.
#include "dynamic.cpp"
extern "C" double pc_likelihood(pairs::Joint* s,const int* band,const double* factor,
              const double* th,const double* beta,double frac,const double* p,int model,double* o){
    using namespace two;
    if(s->ni||s->nr||s->law||s->layout==11||model<0||model>7)return bad;
    Signal bin(th),shorter(p+21);
    for(int j=0;j<s->ng;++j){
        auto& a=s->obs[j];
        if(a.b<.5)continue;
        double b=beta[band[j]];
        // th points towards Ba from Bb. For a dark short perturber in
        // Ba, the extra displacement in ps_eval must also be diluted.
        double dx=(frac-b)*bin.sky(a.t,a.e,a.n);
        if(model&2)dx-=(model&4?1.-b:b)*shorter.sky(a.t,a.e,a.n);
        a.pf=factor[j]+dx;
    }
    double val=ps_eval(s,p,model&3,o);
    for(int j=0;j<s->ng;++j)s->obs[j].pf=factor[j];
    return val;
}
