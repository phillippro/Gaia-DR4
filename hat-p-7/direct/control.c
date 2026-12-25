// Isolate the forcing of c by removing the internal b orbit. See control.md.
#include "model.h"
static const double levels[] = {10.,9.,8.,6.5,3.};
static double first[5] = {-1.,-1.,-1.,-1.,-1.};
static double qmin=INFINITY,qmax=0.,qstart;
static void check(Sim *s){
    P *p=s->particles;
    V x=dr(p[1],p[0]),v=dv(p[1],p[0]),h=cross(x,v);
    double gm=s->G*(p[0].m+p[1].m);
    double e=norm(diff(times(cross(v,h),1./gm),times(x,1./norm(x))));
    double q=norm2(h)/(gm*(1.+e));
    REQUIRE(isfinite(q) && q>=0. && e<1.);
    if(s->t==0.) qstart=q;
    qmin=fmin(qmin,q); qmax=fmax(qmax,q);
    for(int i=0;i<5;i++) if(q<levels[i] && first[i]<0.) first[i]=s->t;
    if(q<3.) s->status=REB_STATUS_USER;
}
int main(int argc, char **argv){
    REQUIRE(argc==4);
    const int j=atoi(argv[1]);
    const double end=atof(argv[2]), eps=atof(argv[3]);
    Initial d=read_initial(j);
    Sim *s=reb_simulation_create();
    s->G=d.G;
    P inner=reb_particle_com_of_pair(d.init[0],d.init[1]);
    inner.r=0.;
    reb_simulation_add(s,inner);
    for(int i=2;i<d.n;i++) reb_simulation_add(s,d.init[i]);
    REQUIRE(s->N==(unsigned)(2+j%2));
    s->integrator=REB_INTEGRATOR_IAS15;
    s->ri_ias15.epsilon=eps;
    struct rebx_extras *x=rebx_attach(s);
    struct rebx_force *gr=rebx_load_force(x,"gr");
    REQUIRE(gr);
    rebx_set_param_double(x,&gr->ap,"c",CSPEED);
    REQUIRE(rebx_add_force(x,gr));
    s->heartbeat=check;
    const double E0=rebx_gr_hamiltonian(x,gr);
    const V L0=reb_simulation_angular_momentum(s);
    int status=reb_simulation_integrate(s,end);
    REQUIRE((status==REB_STATUS_USER && first[4]>=0.) || (s->t==end && !status));
    REQUIRE(fabs(qstart-d.q0)<1.e-10 && s->ri_ias15.iterations_max_exceeded==0);
    double error=fabs((rebx_gr_hamiltonian(x,gr)-E0)/E0);
    double dl=norm(diff(reb_simulation_angular_momentum(s),L0))/norm(L0);
    printf("%d\t%d\t%d\t%d\t%.15g\t%.15g\t%.12g\t%.12g\t%.15g\t%.15g",j,d.id,d.phase,d.wide,eps,d.q0,qmin,qmax,s->t,qstart);
    for(int k=0;k<5;k++) printf("\t%.15g",first[k]);
    printf("\t%.8g\t%.8g\t%llu\t%.3f\n",error,dl,s->steps_done,clock()/(double)CLOCKS_PER_SEC);
    return 0;
}
