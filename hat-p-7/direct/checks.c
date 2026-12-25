#include "model.h"

// Independent two-body controls. They are not observations or additional experiment branches.
static void precession(void){
    Initial d=read_initial(0);
    d.n=2;
    double a=.1,e=.3, m=1e-10;
    d.init[0]=(P){.m=d.init[0].m};
    d.init[1]=reb_particle_from_orbit(d.G,d.init[0],m,a,e,0,0,0,0);
    Sim *s=create_sim(&d);
    s->ri_ias15.epsilon=1e-10;
    Orbit start=orbit_b(s);
    struct rebx_extras *x=rebx_attach(s);
    struct rebx_force *gr=rebx_load_force(x,"gr");
    rebx_set_param_double(x,&gr->ap,"c",CSPEED);
    REQUIRE(rebx_add_force(x,gr));
    const double revolutions=500.;
    REQUIRE(reb_simulation_integrate(s,revolutions*start.P)==REB_STATUS_SUCCESS);
    double expected=revolutions*6.*M_PI*d.G*d.init[0].m/(a*CSPEED*CSPEED*(1.-e*e));
    double observed=remainder(orbit_b(s).pomega-start.pomega,2.*M_PI);
    printf("GR advance in rad  expected=%.12g observed=%.12g relative_error=%.10g\n",expected,observed,observed/expected-1.);
    REQUIRE(fabs(observed/expected-1.)<.001);
}

static void tide_control(double Qp){
    Initial d=read_initial(0);
    d.n=2;
    double a=.04,e=.3;
    d.init[0]=(P){.m=d.init[0].m,.r=d.init[0].r};
    d.init[1]=reb_particle_from_orbit(d.G,d.init[0],d.init[1].m,a,e,0,0,0,0);
    d.init[1].r=16.9*4.26352e-5;
    Sim *s=create_sim(&d);
    reb_simulation_move_to_com(s);
    Physics f=attach_model(s,d.mean_motion,1.e-10,Qp,-1,NULL);
    V L=total_L(s,&f);
    const double E=energy(s,&f),w=norm(*f.spin[1]);
    REQUIRE(reb_simulation_integrate(s,30.)==REB_STATUS_SUCCESS);
    double dl=norm(diff(total_L(s,&f),L))/norm(L),de=(energy(s,&f)-E)/fabs(E);
    double wf=norm(*f.spin[1]);
    Orbit b=orbit_b(s);
    printf("%s  dL/L=%.9g dE/abs(E)=%.9g spin_start=%.9g spin_end=%.9g e_start=%.8g e_end=%.8g\n",
        Qp?"Dissipative":"Conservative",dl,de,w,wf,e,b.e);
    if(Qp) REQUIRE(dl<1.e-5 && de<0 && wf<w && b.e<e);
    else REQUIRE(dl<1.e-10 && fabs(de)<1.e-9);
}
int main(void){
    precession();
    tide_control(0.);
    tide_control(1.e4);
    return 0;
}
