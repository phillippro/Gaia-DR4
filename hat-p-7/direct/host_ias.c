// IAS15 reference for the conditional weak-stellar-tide experiment.
// Read the stock model, then change only the host lag in REBOUNDx.
// The split executable instead sets the host quality parameter at construction.
#define main allmass_validator_main
#include "work/allmass/src/validation.c"
#undef main

static Physics phys;
static double dmin=INFINITY;
static void check_boundaries(Sim *s){
    P *p=s->particles;
    for(int i=0;i<4;i++) if(i!=1){
        double d=norm(dr(p[1],p[i]));
        if(!i) dmin=fmin(dmin,d);
        REQUIRE(d>=2.*p[1].r*cbrt(p[i].m/p[1].m));
        for(int k=i+1;k<4;k++) if(k!=1) REQUIRE(norm(dr(p[i],p[k]))>=phys.td);
    }
}
int main(int argc,char **argv){
    REQUIRE(argc==2 || (argc==3 && !strcmp(argv[2],"--short")));
    Anchor a=get_anchor(argv[1]);
    REQUIRE(a.data.n==4 && a.data.j==125 && a.inside && a.epsilon==1.e-8 && a.Qp==10000.);
    REQUIRE(a.yr>a.first && a.yr<a.first+555.);
    Sim *s=create_sim(&a.data);
    s->t=a.yr;
    phys=attach_model(s,a.data.mean_motion,a.epsilon,a.Qp,1,a.spin);
    phys.lag[0]/=10.;
    rebx_set_param_double(phys.extras,(struct rebx_node**)&s->particles[0].ap,"tau",phys.lag[0]);
    for(int i=0;i<2;i++){
        double *value=rebx_get_param(phys.extras,s->particles[i].ap,"tau");
        REQUIRE(value && *value==phys.lag[i]);
        REQUIRE(fabs((*value)*(2.*a.data.mean_motion)*(i?1.e4:1.e8)-1.)<1.e-14);
    }
    double err=0.,serr=0.,kerr=0.;
    s->heartbeat=check_boundaries;
    s->exact_finish_time=1;
    s->dt=1.e-4;
    double times[]={a.yr,a.first+1000.,a.first+5000.,a.first+10000.};
    if(argc==3) times[1]=a.first+555.;
    puts("j\tyr\ta\te\tpsi\twA\twb\tdmin\trdis\ttau_A\ttau_b\tmax_accel_rel\tmax_spin_rel\tmax_kick_rel\tsteps\twarnings\tcpu_s");
    for(int k=0;k<(argc==3 ? 2 : 4);k++){
        if(k) REQUIRE(reb_simulation_integrate(s,times[k])==REB_STATUS_SUCCESS);
        REQUIRE(s->t==times[k] && !s->ri_ias15.iterations_max_exceeded);
        check_boundaries(s);
        Params p;
        Phase y;
        setup(s,&phys,&p,&y);
        force_test(s,&phys,&p,&y,&err,&serr,&kerr);
        REQUIRE(err<1.e-7 && serr<5.e-8 && kerr<1.e-8);
        P *b=s->particles;
        Orbit o=reb_orbit_from_particle(s->G,b[1],b[0]);
        double psi=angle(o.hvec,*phys.spin[0]);
        REQUIRE(isfinite(psi+o.a+o.e) && o.a>0 && o.e<1.);
        printf("%d\t%.17g\t%.17g\t%.17g\t%.14g\t%.15g\t%.15g\t%.15g\t%.15g\t%.17g\t%.17g\t%.9g\t%.9g\t%.9g\t%" PRIu64 "\t%" PRIu64 "\t%.4f\n",
            a.data.j,s->t,o.a,o.e,psi,norm(*phys.spin[0]),norm(*phys.spin[1]),
            dmin,phys.td,phys.lag[0],phys.lag[1],err,serr,kerr,s->steps_done,
            s->ri_ias15.iterations_max_exceeded,(double)clock()/CLOCKS_PER_SEC);
        REQUIRE(!fflush(stdout));
    }
    return 0;
}
