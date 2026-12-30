// Evaluate pairs of spectral shifts with a common unknown systemic velocity.
// C has four cubes of coefficients for 1D cubic splines, H the 2D cross
// term per pixel mask. No common-template power or data terms are omitted.
#include <cmath>
#include <algorithm>
namespace {
inline int weights(double x, double *w){
    const int j=static_cast<int>(std::floor(x));
    double d=x-j,p=d*d,q=p*d;
    w[0]=(1.+3.*(p-d)-q)/6.;w[1]=(4.-6.*p+3.*q)/6.;
    w[2]=(1.+3.*(d+p-q))/6.;w[3]=q/6.;
    return j-1;
}
inline double dot(const double* x,const double* w){
    return x[0]*w[0]+x[1]*w[1]+x[2]*w[2]+x[3]*w[3];
}
inline double phi(double z) {
    if (z>8.)return 0.;
    if (z< -30.){
        const double h=1./(z*z);
        return -.5*z*z-.9189385332046727-std::log(-z)+std::log1p(h*(-1.+h*(3.+h*(-15.+h*105.))));
    }
    return std::log(.5*std::erfc(-z*.7071067811865475));
}
inline double marginal(double x,double y){
    constexpr double p=1./(.55*.55);
    static const double f0=.5*p-.5*std::log(p)+phi(1./.55);
    const double a=y+p,b=x+p;
    return .5*b*b/a-.5*std::log(a)+phi(b/std::sqrt(a))-f0;
}
}
extern "C" int velocities(int n,int m,int bins,int q,int stride,double offset,double step,double scatter,
           const double* __restrict__ C,const double* __restrict__ H,const int* __restrict__ lab,
           const double* __restrict__ prec,const double* __restrict__ u,const double* __restrict__ v,
           const double* __restrict__ f,double* __restrict__ X,double* __restrict__ Y,
           double* __restrict__ Z,double* __restrict__ W){
    const long size=(long)m*q;
    for(int i=0;i<n;i++){
        const double f2=f[i],f1=1.-f2;
        const long a=(long)i*bins;
        for(int j=0;j<m;j++){
            if(prec[j]==0.)continue;
            double wx[4],wy[4];
            const int s=weights((u[i*m+j]+offset)/step,wx);
            const int t=weights((v[i*m+j]+offset)/step,wy);
            if (s<0||t<0||s+stride*(bins-1)+3>=q||t+stride*(bins-1)+3>=q) return i+1;
            for(int g=0;g<bins;g++){
                const int sh=g*stride;
                auto l=C+j*q+s+sh;auto r=C+j*q+t+size+sh;
                auto d=H+((long)lab[j]*q+s+sh)*q+t+sh;
                const double c=wx[0]*dot(d,wy)+wx[1]*dot(d+q,wy)+wx[2]*dot(d+2*q,wy)+wx[3]*dot(d+3*q,wy);
                const double y=prec[j]*(f1*dot(l,wx)+f2*dot(r,wy));
                const double b=prec[j]*(f1*f1*dot(l+2*size,wx)+f2*f2*dot(r+2*size,wy)+2.*f1*f2*c);
                const double h=1.+scatter*b;
                X[a+g]+=y/h;
                Y[a+g]+=b/h;
                if(scatter>0.)Z[a+g]+=.5*(scatter*y*y/h-std::log(h));
                if (W)W[a+g]+=marginal(y,b);
            }
        }
    }
    return 0;
}
