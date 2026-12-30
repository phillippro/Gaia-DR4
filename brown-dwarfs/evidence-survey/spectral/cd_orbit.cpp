// Reuse the validated Cartesian state propagator. Position in mas, velocity in au/yr.
#include "../lib/orbit.cpp"
extern "C" void cd_propagate(int n,int nt,const double *t,const double *pars,double *obs,double *logp,double *info){
    for(int i=0;i<n;++i){
        const double *p=pars+8*i; // x,y,vx,vy,plx,z,vz,total
        State r;
        double plx=p[4];r.r={p[0]/plx,p[1]/plx,p[5]};r.v={p[2]/plx,p[3]/plx,p[6]};
        logp[i]=INVALID;
        if(!(p[7]>.12&&p[7]<.90&&plx>30.&&plx<60.))continue;
        if(!r.init(p[7],20.,2000.))continue;
        logp[i]=r.logprior(plx);info[2*i]=r.a;info[2*i+1]=r.e;
        for(int j=0;j<nt;++j){
            double *out=obs+3*(i*nt+j);
            r.get(t[j],out[0],out[1],out[2]);
            out[0]*=plx;out[1]*=plx;
        }
    }
}
