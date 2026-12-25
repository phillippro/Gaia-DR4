#ifndef HP7_MODEL_H
#define HP7_MODEL_H
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>
#include <time.h>
#include "rebound.h"
#include "reboundx.h"

// Baseline is the model in hat-p-7-cascade/batch/tidal.py with all forces active from t=0.
#define CSPEED 63241.077
#define DEG (180./M_PI)
#define REQUIRE(x) do { if (!(x)) { fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #x); exit(2); } } while(0)
typedef struct reb_vec3d V;
typedef struct reb_particle P;
typedef struct reb_simulation Sim;
typedef struct reb_orbit Orbit;
typedef struct {
    int j, id, phase, wide, source, n;
    double q0, G, mean_motion;
    P init[4];
} Initial;
typedef struct {
    struct rebx_extras *extras;
    struct rebx_force *gr, *tide;
    int full;
    double inertia[2], lag[2], td;
    V *spin[2];
} Physics;
static inline double norm2(V a){return a.x*a.x+a.y*a.y+a.z*a.z;}
static inline double norm(V a){return sqrt(norm2(a));}
static inline V diff(V a, V b){return (V){a.x-b.x,a.y-b.y,a.z-b.z};}
static inline V plus(V a, V b){return (V){a.x+b.x,a.y+b.y,a.z+b.z};}
static inline V times(V a,double k){return (V){a.x*k,a.y*k,a.z*k};}
static inline V dr(P a,P b){return (V){a.x-b.x,a.y-b.y,a.z-b.z};}
static inline V dv(P a,P b){return (V){a.vx-b.vx,a.vy-b.vy,a.vz-b.vz};}
static inline V cross(V a,V b){return (V){a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
static inline double dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
static inline double angle(V a,V b){return DEG*atan2(norm(cross(a,b)),dot(a,b));}
static inline Initial read_initial(int j){
    Initial d={0};
    char buf[4096];
    FILE *fp=fopen("inputs/states.txt","r"); REQUIRE(fp && j>=0 && j<192);
    for(int i=0;i<=j;++i) REQUIRE(fgets(buf,sizeof(buf),fp));
    fclose(fp);
    int offset;
    REQUIRE(sscanf(buf,"%d%d%d%d%d%lf%lf%lf%d%n",&d.j,&d.id,&d.phase,&d.wide,&d.source,&d.q0,&d.G,&d.mean_motion,&d.n,&offset)==9);
    REQUIRE(d.j==j && j==8*(d.id-50)+2*d.phase+d.wide && d.wide==j%2 && d.n==3+d.wide);
    for(int i=0;i<d.n;++i){
        P *p=&d.init[i];
        int used;
        REQUIRE(sscanf(buf+offset,"%lf%lf%lf%lf%lf%lf%lf%lf%n",&p->m,&p->r,&p->x,&p->y,&p->z,&p->vx,&p->vy,&p->vz,&used)==8);
        offset+=used;
    }
    return d;
}
static inline Sim *create_sim(Initial *d){
    Sim *s=reb_simulation_create();
    s->G=d->G;
    for(int i=0;i<d->n;i++) reb_simulation_add(s,d->init[i]);
    return s;
}
static inline Physics attach_model(Sim *s, double n, double eps, double Qp, int full, const V *spins){
    Physics f={0};
    s->integrator=REB_INTEGRATOR_IAS15;
    s->ri_ias15.epsilon=eps;
    s->exact_finish_time=0;
    f.full=full; // 0 = primary-source GR, 1 = all masses 1PN, -1 = no GR.
    f.extras=rebx_attach(s);
    if(full>=0){
        f.gr=rebx_load_force(f.extras,full ? "gr_full" : "gr");
        REQUIRE(f.gr);
        rebx_set_param_double(f.extras,&f.gr->ap,"c",CSPEED);
        REQUIRE(rebx_add_force(f.extras,f.gr));
    }
    P *p=s->particles;
    f.td=2*p[1].r*cbrt(p[0].m/p[1].m);
    f.tide=rebx_load_force(f.extras,"tides_spin");
    REQUIRE(f.tide && rebx_add_force(f.extras,f.tide));
    for(int i=0;i<2;i++){
        const double period=i?10./24.:7.;
        const V w=spins?spins[i]:(V){0.,0.,2.*M_PI*365.25/period};
        f.lag[i]=Qp==0.?0.:1./(2.*n*(i?Qp:1e7));
        f.inertia[i]=(i?.25:.08)*p[i].m*p[i].r*p[i].r;
        struct rebx_node **ap=(struct rebx_node **)&p[i].ap;
        rebx_set_param_double(f.extras,ap,"k2",i?.5:.03);
        rebx_set_param_double(f.extras,ap,"tau",f.lag[i]);
        rebx_set_param_double(f.extras,ap,"I",f.inertia[i]);
        rebx_set_param_vec3d(f.extras,ap,"Omega",w);
        f.spin[i]=rebx_get_param(f.extras,p[i].ap,"Omega");
        REQUIRE(f.spin[i]);
    }
    rebx_spin_initialize_ode(f.extras,f.tide);
    REQUIRE(s->N_odes==1 && s->odes[0]->length==6 && s->force_is_velocity_dependent);
    return f;
}
static inline double energy(Sim *s,Physics *f){
    double e=f->full<0 ? reb_simulation_energy(s) : (f->full?rebx_gr_full_hamiltonian(f->extras,f->gr):rebx_gr_hamiltonian(f->extras,f->gr));
    return e+rebx_tides_spin_energy(f->extras);
}
static inline V total_L(Sim *s,Physics *f){
    return plus(reb_simulation_angular_momentum(s),plus(times(*f->spin[0],f->inertia[0]),times(*f->spin[1],f->inertia[1])));
}
static inline Orbit orbit_b(Sim *s){
    return reb_orbit_from_particle(s->G,s->particles[1],s->particles[0]);
}
static inline Orbit orbit_c(Sim *s){
    return reb_orbit_from_particle(s->G,s->particles[2],reb_simulation_com_range(s,0,2));
}
#endif
