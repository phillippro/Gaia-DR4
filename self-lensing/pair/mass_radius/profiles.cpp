// Sample optically dark and luminous conjunctions on a common exposure grid.
#include "lens/finite.hpp"
extern "C" void profiles(int n,const double *x,int m,const double *hrs,double *y) {
 for (int i=0;i<n;i++,x+=12) {
    double b=x[0],c=x[1],tau=24*x[2],tau2=24*x[3],re=x[4],rr=x[5]/x[6];
    finite4::Lens lens(re,rr,x[7],x[8]);
    for(int j=0;j<m;j++) {
        double f=0,g=0;
        for(int k=0;k<21;k++){
            double t=hrs[j]+((k+.5)/21.-.5)/6.;
            f+=lens(std::hypot(b,t/tau));
            g-=finite4::eclipse(std::hypot(c,t/tau2),rr);
        }
        *y++=f*(1.e6-x[9])*x[10]/21.;
        *y++=g*x[9]/21.;
    }
 }
}
