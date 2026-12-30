// Gliese 229 Ba/Bb. Wavelength-dependent contrast and a correlated
// closure-phase likelihood. The projection and all units match closure.cpp.
// Versioned separately to permit identity checks against that implementation.
#define PHASE_SENSITIVITY
#include "closure.cpp"
extern "C" void phase_colour(int n,const int* ns,const double* d,const double* uv,
                    const double* sky,const double* basis,double rho,int ar,int fiber,double* out){
    // sky rows: east, north, blue ratio, jitter, middle ratio, red ratio.
    // basis rows: three interpolation weights and detector channel gap.
    // Out: whitened norm squared, logdet, response to a constant offset
    // along each of three projected coordinates, precision of that offset.
    for(int i=0;i<n;++i,uv+=12,sky+=6,out+=6){
        double p[6],v=sky[3]*sky[3];
        for(int j=0;j<6;j++)p[j]=fac*(uv[2*j]*sky[0]+uv[2*j+1]*sky[1]);
        for(int j=0;j<6;j++)out[j]=0.;
        double prev[3]={};
        for(int b=0;b<ns[i];b++,d+=29,basis+=4){
            double F=sky[2]*basis[0]+sky[4]*basis[1]+sky[5]*basis[2];
            if(fiber)F*=coupling(F/(1.+F)*std::hypot(sky[0],sky[1]),d[0]);
            double ph[6];
            for(int j=0;j<6;j++){
                const double q=p[j]/d[0];
                ph[j]=std::atan2(F*std::sin(q),1.+F*std::cos(q))/rad;
            }
            const double a[4]={wrap(d[1]-ph[0]+ph[1]-ph[3]),wrap(d[2]-ph[0]+ph[2]-ph[4]),
                         wrap(d[3]-ph[1]+ph[2]-ph[5]),wrap(d[4]-ph[3]+ph[4]-ph[5])};
            const double* U=d+5;const double* V=d+20;
            double y[3]={},t[3]={};
            for(int j=0;j<3;j++)for(int h=0;h<4;h++)y[j]+=U[4*j+h]*a[h];
            double det=1.;
            for(int j=0;j<3;j++){
                double tmp=0.;
                for(int h=0;h<3;h++)tmp+=V[3*h+j]*y[h];
                double s=d[17+j]+v;
                tmp/=std::sqrt(s);det*=s;
                for(int h=0;h<3;h++)t[h]+=V[3*h+j]*tmp;
            }
            double c=0.;
            if(b && ar)c=basis[3]==1.?rho:std::pow(rho,basis[3]);
            const double l=1.-c*c,prec=1./l;
            for(int j=0;j<3;j++){
                const double u=t[j]-c*prev[j];
                out[0]+=u*u*prec;
                out[2+j]+=(1.-c)*u*prec;
                prev[j]=t[j];
            }
            out[5]+=(1.-c)*(1.-c)*prec;
            out[1]+=std::log(det*l*l*l);
        }
    }
}

