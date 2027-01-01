/* C shim around the locally installed REBOUND 4 public API. */
#include <math.h>
#include "rebound.h"
int march(const double *y, int n, double G, double eps, int nreq,
          const double *times, const int *bodies, double *states, double *err){
    if(nreq==0)return 0;
    struct reb_simulation* sim=reb_simulation_create();
    sim->integrator=REB_INTEGRATOR_IAS15;sim->G=G;
    sim->ri_ias15.epsilon=eps;
    sim->dt=(times[nreq-1]<0.)? -1.e-4:1.e-4;
    sim->exact_finish_time=1;
    for(int i=0;i<n;i++,y+=7){
        struct reb_particle b={0};
        b.m=y[0];b.x=y[1];b.y=y[2];b.z=y[3];
        b.vx=y[4];b.vy=y[5];b.vz=y[6];
        reb_simulation_add(sim,b);
    }
    double energy=reb_simulation_energy(sim);
    struct reb_vec3d h=reb_simulation_angular_momentum(sim);
    double h0=sqrt(h.x*h.x+h.y*h.y+h.z*h.z);
    for(int i=0;i<nreq;i++,states+=6){
        if(fabs(sim->t-times[i])>3.e-14){
            if(reb_simulation_integrate(sim,times[i])!=REB_STATUS_SUCCESS){
                reb_simulation_free(sim);
                return 1;
            }
        }
        const struct reb_particle a=sim->particles[bodies[i]];
        states[0]=a.x;states[1]=a.y;states[2]=a.z;
        states[3]=a.vx;states[4]=a.vy;states[5]=a.vz;
    }
    double e=fabs(reb_simulation_energy(sim)/energy-1.);
    struct reb_vec3d j=reb_simulation_angular_momentum(sim);
    j.x-=h.x;j.y-=h.y;j.z-=h.z;
    double rel=sqrt(j.x*j.x+j.y*j.y+j.z*j.z)/h0;
    reb_simulation_free(sim);
    if(!isfinite(e+rel))return 2;
    if(e>err[0])err[0]=e;
    if(rel>err[1])err[1]=rel;
    return 0;
}
