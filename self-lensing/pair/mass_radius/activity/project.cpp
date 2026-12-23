// Apply a normalized finite-source prediction to the historical fixed image windows.
#include "../lens/finite.hpp"
extern "C" void project(int n,const double *p,int m,const double *t,const double *w,
                         double dt,double *out) {
    for(int j=0;j<n;j++,p+=8) {
        const double P=p[0],tc=p[1],b=p[2],tau=p[3]/48/std::sqrt(1-b*b);
        finite4::Lens lens(p[4],p[5],p[6],p[7]);
        double total=0;
        for(int i=0;i<m;i++){
            double x=std::remainder(t[i]-tc,P);
            if(std::abs(x)>2*tau+dt/2) continue;
            int steps=(std::abs(std::hypot(b,x/tau)-1)>.08+dt/(2*tau))?5:21;
            double flux=0;
            for(int k=0;k<steps;k++) {
                double u=(x+dt*((k+.5)/steps-.5))/tau;
                flux+=lens(std::sqrt(b*b+u*u));
            }
            total+=flux*w[i]/steps;
        }
        out[j]=total/lens(b);
    }
}
