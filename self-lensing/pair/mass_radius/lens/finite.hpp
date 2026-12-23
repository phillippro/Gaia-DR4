#pragma once
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <vector>

namespace finite4 {
// All three lengths are measured in units of the primary radius.
// Table axes: R_E / R1, R_WD / R_E, d / R1, mu power.
inline std::vector<float> table;
inline constexpr int NR=17, NK=193, ND=511;
inline constexpr double PI=3.14159265358979323846;
struct Cubic {
    int base;
    double w[4];
    Cubic(double x, int n, int offset=0) {
        int i=std::clamp(int(x)-1,0,n-4);
        base=i+offset;
        double t=x-i;
        w[0]=(1-t)*(2-t)*(3-t)/6;
        w[1]=t*(2-t)*(3-t)/2;
        w[2]=t*(t-1)*(3-t)/2;
        w[3]=t*(t-1)*(t-2)/6;
    }
};
inline Cubic angular(double d){
    if(d<.8) return Cubic(d*100.,81);
    if(d<.95) return Cubic((d-.8)*500.,76,80);
    if(d<1.05) return Cubic((d-.95)*2000.,201,155);
    if(d<1.2) return Cubic((d-1.05)*500.,76,355);
    return Cubic((d-1.2)*100.,81,430);
}
// Quadratic limb darkening law I/I0=1-u*(1-mu)-v*(1-mu)^2.
// Reuse a Lens object throughout each conjunction.
struct Lens {
    Cubic a,b;
    double c0,c1,c2;
    bool ok;
    Lens(double re,double rr,double u,double v=0)
        :a((re-.010)*400,NR),b(64*rr/re,NK) {
        double norm=2*re*re/(1-u/3-v/6);
        c0=(1-u-v)*norm;
        c1=(u+2*v)*norm;
        c2=-v*norm;
        ok=!table.empty() && re>=.01 && re<=.05 && rr>=0 && rr<=3*re;
    }
    inline double operator()(double d) const {
        if(!ok || !(d>=0)) return std::numeric_limits<double>::quiet_NaN();
        if(d>2) return 0;
        const Cubic z=angular(d);
        double val=0;
        for(int i=0;i<4;i++){
            double row=0;
            for(int j=0;j<4;j++){
                const float* p=table.data()+3*(((a.base+i)*NK+b.base+j)*ND+z.base);
                double term=0;
                for(int l=0;l<4;l++,p+=3) term+=z.w[l]*(c0*p[0]+c1*p[1]+c2*p[2]);
                row+=b.w[j]*term;
            }
            val+=a.w[i]*row;
        }
        return val;
    }
};
inline double pulse(double d,double re,double rr,double u,double v=0) {
    return Lens(re,rr,u,v)(d);
}
// Fraction of a uniformly bright WD disk behind an opaque spherical primary.
inline double eclipse(double d,double rr){
    if(d>=1+rr) return 0;
    if(d<=1-rr) return 1;
    const double q=(d-1)*(d+1)+rr*rr;
    const double x=std::clamp(q/(2*d*rr),-1.,1.);
    const double h=rr*std::sqrt(std::max(0.,1-x*x));
    const double y=d-rr*x;
    return std::clamp((rr*rr*std::acos(x)+std::atan2(h,y)-d*h)/(PI*rr*rr),0.,1.);
}
} // namespace finite4

extern "C" int load_lens(const char* path){
    using namespace finite4;
    auto* f=std::fopen(path,"rb");
    if(!f) return 0;
    char buf[8];
    constexpr size_t n=3*NR*NK*ND;
    std::vector<float> t(n);
    bool ok=(std::fread(buf,1,8,f)==8 && std::memcmp(buf,"FINITE4A",8)==0
        && std::fread(t.data(),sizeof(float),n,f)==n && std::fgetc(f)==EOF);
    std::fclose(f);
    if(!ok) return 0;
    table.swap(t);
    return 1;
}
