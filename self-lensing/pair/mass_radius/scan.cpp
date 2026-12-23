// Hold all orbital parameters fixed. The varied deflector mass OR opaque
// radius is deliberately decoupled from dynamics and emitted flux for a test.
#include "forward.cpp"
extern "C" void scan(int n,const double *params,const double *tess,int opt,int g,const double *grid,double *result) {
    for(int i=0;i<n;i++,params+=18){
        Orbit o(params,true,false);
        double z=o.z[0];
        for(int k=0;k<g;k++) {
            if(opt==1) o.z[0]=z*grid[k]/(o.q*o.m);
            if(opt==2) o.r2=grid[k]*6371./rs;
            double out[27]={};
            joint_curve(o,tess,out,params,0);
            *result++=out[21]-.5*out[22];
        }
    }
}
