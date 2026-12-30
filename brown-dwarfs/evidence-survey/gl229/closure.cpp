// Measured closure phases. One datum has four measured phases (deg), a
// rank-three projection, and the spectrum of its projected 3x3 covariance.
// For every baseline use the phase of 1 + flux_ratio exp(-i 2 pi u.r/lambda).
#include <cmath>
#include <algorithm>
#include <array>
namespace {
constexpr double pi = 3.14159265358979323846, rad=pi/180., fac=-2*pi*rad/3600000.;
inline double wrap(double x){return x-360.*std::nearbyint(x/360.);}
}
#ifdef PHASE_SENSITIVITY
// Fraction of a filled, circular D=8 m pupil coupled to a Gaussian
// fibre with w0 = 0.32 D. Moment expansion of J0, sufficient at 0–6 mas.
inline double coupling(double rho,double wavelength) {
    constexpr double r=4., w=2.56, A=r*r/(2*w*w);
    const double h=pi*r*rho*rad/3600000./wavelength;
    const double z=-h*h;
    const double ea=std::exp(-A);
    double I=(1.-ea)/A,I0=I,t=1.,u=I;
    for(int k=1;k<=6;k++){
        I=(k*I-ea)/A;t*=z/(k*k);u+=t*I;
    }
    return u*u/(I0*I0);
}
extern "C" void phase_extra(
#else
extern "C" void closures(
#endif
    int ne, const int *ns, const double *d, const double *uv,
    const double *xycj, double corr, double *out
#ifdef PHASE_SENSITIVITY
    ,int technique
#endif
) {
#ifdef PHASE_SENSITIVITY
    constexpr int stride=5;
#else
    constexpr int stride=2;
#endif
    for (int i=0; i<ne; i++,uv+=12,xycj+=4,out+=stride) {
        double phase[6];
        for (int t=0;t<6;t++) phase[t]=fac*(uv[2*t]*xycj[0]+uv[2*t+1]*xycj[1]);
        const double contrast=xycj[2], v=xycj[3]*xycj[3];
        double chi=0.,ld=0.,sum[3]={};
        for (int b=0;b<ns[i];b++,d+=29) {
            double arg[6];const double inv=1./d[0];
            double f=contrast;
#ifdef PHASE_SENSITIVITY
            if(technique&1)f*=coupling(contrast/(1.+contrast)*std::hypot(xycj[0],xycj[1]),d[0]);
#endif
            for(int t=0;t<6;t++) {
                const double p=phase[t]*inv;
                arg[t]=std::atan2(f*std::sin(p),1.+f*std::cos(p))/rad;
            }
            double r[4]={d[1]-arg[0]+arg[1]-arg[3],d[2]-arg[0]+arg[2]-arg[4],
                         d[3]-arg[1]+arg[2]-arg[5],d[4]-arg[3]+arg[4]-arg[5]};
#ifdef PHASE_SENSITIVITY
            if(!(technique&2))
#endif
            for(double &a:r)a=wrap(a);
            double u[3]={},w[3]={};
            for(int l=0;l<3;l++)for(int t=0;t<4;t++) u[l]+=d[5+4*l+t]*r[t];
            const auto V=d+20;
            double prod=1.;
            for(int l=0;l<3;l++){
                for(int t=0;t<3;t++) w[l]+=V[3*t+l]*u[t];
                double L=d[17+l]+v;
                w[l]/=std::sqrt(L);
                chi+=w[l]*w[l];
                prod*=L;
            }
            ld+=std::log(prod);
            for(int l=0;l<3;l++)for(int t=0;t<3;t++) sum[l]+=V[3*l+t]*w[t];
        }
        const double a=(ns[i]-1)*corr;
        for(double m:sum)chi-=m*m*(corr/(1.+a));
#ifdef PHASE_SENSITIVITY
        for (int j=0;j<3;j++)out[2+j]=sum[j];
#endif
        out[0]=chi/(1.-corr);
        out[1]=ld+3.*((ns[i]-1)*std::log1p(-corr)+std::log1p(a));
    }
}

