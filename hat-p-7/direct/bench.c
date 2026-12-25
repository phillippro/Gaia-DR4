#include "model.h"
int main(int argc, char **argv){
    REQUIRE(argc>=5);
    Initial d=read_initial(atoi(argv[1]));
    double T=atof(argv[2]),a=atof(argv[3]),e=atof(argv[4]);
    if(a>0){
        d.init[1]=reb_particle_from_orbit(d.G,d.init[0],d.init[1].m,a,e,0.,0.,0.,0.);
        d.init[1].r=16.9*4.26352e-5;
        d.n=2;
    }
    Sim *s=create_sim(&d);
    Physics f=attach_model(s,d.mean_motion,argc>5?atof(argv[5]):1e-8,1e4,0,NULL);
    s->exit_min_distance=f.td;
    V L=total_L(s,&f);
    double E=energy(s,&f);
    clock_t t=clock();
    int status=reb_simulation_integrate(s,T);
    Orbit b=orbit_b(s);
    double dt=(clock()-t)/(double)CLOCKS_PER_SEC;
    printf("j=%d t=%g a=%.9g e=%.9g status=%d steps=%llu sec=%.3g sec/Myr=%.5g dL/L=%.3g dE=%.8g Omega_b=%g\n",d.j,s->t,b.a,b.e,status,(unsigned long long)s->steps_done,dt,dt*1e6/s->t,norm(diff(total_L(s,&f),L))/norm(L),energy(s,&f)-E,norm(*f.spin[1]));
}
