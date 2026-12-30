// Evaluate the same cubic interpolants as scipy.interpolate.CubicSpline.
// Weights index rows, not wavelengths. Grouping happens after whitening,
// projection, antiphase rotation, interpolation and evaluation at each
// integration's own uv. No averaging of measurements or baselines.
#include <cmath>
#include <cstdint>
#include <limits>
#include <algorithm>
namespace {
inline double poly(const double* c, int stride, double f) {
    return ((c[0]*f+c[stride])*f+c[2*stride])*f+c[3*stride];
}
}
extern "C" int terms_uv(
    int nr,int n,int ng,const double* u,const std::uintptr_t* xp,const std::uintptr_t* cp,
    const int* counts,const int* group,const double* pos,const double* weights,
    int batch, double* output) {
    // shape (ng,2,n), signed weights affect only the numerator
    if(nr<=0 || ng<=0 || n<=0 || batch<=0 || n%batch) return 1;
    const int width=n/batch;
    for(int j=0;j<nr;++j) {
        if(batch==1 && weights && weights[j]==0.0) continue;
        const double* x=reinterpret_cast<const double*>(xp[j]);
        const double* c=reinterpret_cast<const double*>(cp[j]);
        const int k=counts[j];const int g=group?group[j]:j;
        if(k<1 || g<0 || g>=ng) return 2;
        const double du=u[3*j],dv=u[3*j+1];
        const bool factor=(u[3*j+2]!=0.);
        double *top=output+static_cast<std::size_t>(g)*2*n, *bot=top+n;
        const double inv=k/(x[k]-x[0]);
        for(int l=0;l<batch;++l){
            const double w=weights?weights[l*nr+j]:1.;
            if(w==0.)continue;
            for(int i=l*width;i<(l+1)*width;++i) {
                const double t=du*pos[2*i]+dv*pos[2*i+1];
                if(!(t>=x[0] && t<=x[k])) return 3;
                int h=std::min(k-1,static_cast<int>((t-x[0])*inv));
                while(h>0 && t<x[h]) --h;
                while(h<k-1 && t>=x[h+1]) ++h;
                const double f=t-x[h];
                const double *d=c+6*h;
                const double ca=std::cos(t),sa=std::sin(t);
                const int z=6*k;
                double a=poly(d,z,f)*ca+poly(d+1,z,f)*sa;
                double b=poly(d+2,z,f)+poly(d+4,z,f)*(ca*ca-sa*sa)+poly(d+5,z,f)*(2.*ca*sa);
                if(factor){a*=t; b*=t*t;}
                top[i]+=w*a;
                bot[i]+=std::abs(w)*b;
            }
        }
    }
    return 0;
}

