// Isolate circular work at an instant using the unmodified REBOUNDx force.
#include "model.h"

int main(void) {
    Initial d=read_initial(125);
    const double M=d.init[0].m, m=d.init[1].m, R=d.init[0].r, mu=d.G*(M+m);
    const double a=.03, n=sqrt(mu/(a*a*a));
    const double tau=1./(2.*d.mean_motion*1.e7);
    const double scale=96.*.03*tau*mu*(m/M)*pow(R,5);
    const double spin_rates[]={.2,.2,.2,1.,1.6,1.6};
    const double angles[]={0.,60.,180.,0.,0.,120.};
    for (int k=0;k<6;k++){
        const double theta=angles[k]/DEG, w=spin_rates[k]*n;
        const V spins[2]={{w*sin(theta),0.,w*cos(theta)},{0.,0.,n}};
        Sim *s=reb_simulation_create();
        s->G=d.G;
        reb_simulation_add(s,(P){.m=M,.r=R});
        reb_simulation_add(s,(P){.m=m,.r=d.init[1].r,.x=a,.vy=a*n});
        reb_simulation_move_to_com(s);
        Physics f=attach_model(s,d.mean_motion,1.e-10,1.e4,-1,spins);
        REQUIRE(f.tide && f.lag[0]==tau);
        reb_simulation_update_acceleration(s);
        P *p=s->particles;
        const double power=(p[1].vy-p[0].vy)*(p[1].ay-p[0].ay);
        // d(-mu/(2a))/dt = v . a_rel. Here x and z velocities vanish.
        const double got=16.*pow(a,9)*power/mu;
        const double expected=-scale*(1.-spin_rates[k]*cos(theta));
        const double error=fabs(got-expected)/scale;
        printf("rate/n=%g tilt=%g slope_over_scale=%.12g expected=%.12g absolute_scaled_error=%.5g\n",
               spin_rates[k],angles[k],got/scale,expected/scale,error);
        REQUIRE(isfinite(error) && error<1.e-10);
        // The simulation cleanup callback still refers to the extras object.
        reb_ode_free(s->odes[0]);
        reb_simulation_free(s);
        rebx_free(f.extras);
    }
    return 0;
}
