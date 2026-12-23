// Time in minutes about nominal conjunction, projected lengths in primary radii.
#include "../../lens/finite.hpp"
extern "C" void synth(int n,const double *x,int m,const double *minutes,
                      double step, int subs,double *out) {
    for(int i=0;i<n;i++,x+=8) {
        const double dt=x[0], tau=x[1], b=x[2];
        finite4::Lens lens(x[3],x[4],x[5],x[6]);
        for(int j=0;j<m;j++) {
            double t=minutes[j]-dt;
            double f=0.;
            if(std::abs(t)-step/2<2*tau) {
                for(int k=0;k<subs;k++){
                    double w=t+step*((k+.5)/subs-.5);
                    f+=lens(std::sqrt(b*b+w*w/(tau*tau)));
                }
            }
            *out++=f*(1-x[7])*1e6/subs;
        }
    }
}
