#include "model.h"

// The two-body 1PN advance depends on the sum of the two masses.
int main(void){
    for(int i=0;i<2;i++){
        Initial d=read_initial(96);
        d.n=2;
        double a=.18,e=.53,mt=i?d.init[2].m:d.init[1].m;
        d.init[0]=(P){.m=d.init[0].m};
        d.init[1]=reb_particle_from_orbit(d.G,d.init[0],mt,a,e,.11,.3,.6,.4);
        Sim *s=create_sim(&d);
        reb_simulation_move_to_com(s);
        s->ri_ias15.epsilon=1.e-10;
        Orbit b=orbit_b(s);
        struct rebx_extras *x=rebx_attach(s);
        struct rebx_force *gr=rebx_load_force(x,"gr_full");
        REQUIRE(gr);
        rebx_set_param_double(x,&gr->ap,"c",CSPEED);
        REQUIRE(rebx_add_force(x,gr));
        double E=rebx_gr_full_hamiltonian(x,gr);
        const double norbits=500.;
        REQUIRE(reb_simulation_integrate(s,norbits*b.P)==REB_STATUS_SUCCESS);
        double theory=6.*M_PI*norbits*s->G*(d.init[0].m+mt)/(CSPEED*CSPEED*a*(1.-e*e));
        double observed=remainder(orbit_b(s).pomega-b.pomega,2.*M_PI);
        double error=(rebx_gr_full_hamiltonian(x,gr)-E)/fabs(E);
        printf("gr_full mass_ratio=%.10g theory=%.10g observed=%.10g rel_error=%.9g rel_dE=%.8g\n",
                mt/d.init[0].m,theory,observed,observed/theory-1.,error);
        REQUIRE(fabs(observed/theory-1.)<.001 && fabs(error)<1.e-7);
    }
    return 0;
}
