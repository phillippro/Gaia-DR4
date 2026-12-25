// Optional instantaneous-force check of the note's nominal period derivative.
// Compile in direct/ with the library built by build.sh. No time integration.
#include "model.h"

int main(void) {
    const double G=39.476926421373, M=1.51, m=1.84/1047.35, mu=G*(M+m);
    const double n0=sqrt(mu/27.), period=2.204735417/365.25, n=2*M_PI/period, a=cbrt(mu/(n*n));
    const double omega=2*M_PI*365.25/7., angles[]={83.,90.,111.};
    for(int k=0;k<3;++k) for(int w=1;w<=10;w*=10){
        const double theta=angles[k]*M_PI/180.;
        const V spins[2]={{omega*sin(theta),0.,omega*cos(theta)},{0.,0.,n}};
        Sim *s=reb_simulation_create();
        s->G=G;
        reb_simulation_add(s,(P){.m=M,.r=1.99*.00465047});
        reb_simulation_add(s,(P){.m=m,.r=16.9*4.26352e-5,.x=a,.vy=a*n});
        reb_simulation_move_to_com(s);
        Physics f=attach_model(s,n0,1e-10,1e4,-1,spins);
        P *p=s->particles;
        rebx_set_param_double(f.extras,(struct rebx_node **)&p[0].ap,"tau",f.lag[0]/w);
        reb_simulation_update_acceleration(s);
        const double power=(p[1].vy-p[0].vy)*(p[1].ay-p[0].ay);
        const double pdot=period*3.*a*power/mu;
        const double analytic=-18.*.03*f.lag[0]/w*n*n*(m/M)*pow(p[0].r/a,5)
                              *(1.-omega*cos(theta)/n)*period;
        REQUIRE(isfinite(pdot) && fabs(pdot/analytic-1.)<1.e-9);
        printf("psi=%.0f lag_fraction=%g dP_ms_per_year=%.9f relative_error=%.3g\n",
               angles[k],1./w,pdot*365.25*86400000.,fabs(pdot/analytic-1.));
        reb_ode_free(s->odes[0]);
        reb_simulation_free(s);
        rebx_free(f.extras);
    }
    return 0;
}
