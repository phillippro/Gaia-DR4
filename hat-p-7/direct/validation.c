#include "compact.h"

static void force_test(Sim *s,Physics *f,const Params *p,const Phase *y,double *orb,double *spin,double *kickerr){
    Geometry g;
    geometry(p,y,&g);
    V v[4];
    for(int i=1;i<p->n;i++) v[i]=vel(y->jac+i);
    Rates r;
    rates(p,y,&g,v,y->spin,&r);
    reb_simulation_update_acceleration(s);
    P a[4]={0};
    reb_particles_transform_inertial_to_jacobi_acc(s->particles,a,s->particles,s->N,s->N);
    for(int i=1;i<p->n;i++){
        V residual=diff(plus(g.mono[i],r.dv[i]),acc(&a[i]));
        *orb=fmax(*orb,norm(residual)/norm(g.mono[i]));
        if(i==1) *kickerr=fmax(*kickerr,norm(residual)/norm(r.dv[i]));
    }
    double w[6],wdot[6]={0};
    for(int i=0;i<2;i++){
        w[3*i]=f->spin[i]->x;w[3*i+1]=f->spin[i]->y;w[3*i+2]=f->spin[i]->z;
    }
    s->odes[0]->derivatives(s->odes[0],wdot,w,s->t);
    for(int i=0;i<2;i++){
        V truth={wdot[3*i],wdot[3*i+1],wdot[3*i+2]};
        *spin=fmax(*spin,norm(diff(truth,r.dw[i]))/fmax(1.e-13,norm(truth)));
    }
}

static void verify(Initial in,const V *spins,const char *name){
    Sim *s=create_sim(&in);
    Physics f=attach_model(s,in.mean_motion,1.e-10,1.e4,0,spins);
    // Compare many positions, including arbitrary spin directions. The production rates
    // operate in Jacobi coordinates, the independent library reference is Cartesian.
    double err=0,serr=0,kerr=0,rev=0;
    for(int t=0;t<24;t++){
        Params p;
        Phase y;
        if(t>0){
            reb_simulation_move_to_hel(s);
            for(int i=0;i<2;i++){
                V a={.5+.12*i,sin(.3*t),cos(.9*t)};
                *f.spin[i]=times(a,(i?4400.:330.)/norm(a));
            }
        }
        setup(s,&f,&p,&y);
        force_test(s,&f,&p,&y,&err,&serr,&kerr);
        const double h=elements(&p,&y,1).P/32.;
        Phase z=y;
        Geometry g;
        drift(&p,&z,h*.5);geometry(&p,&z,&g);
        REQUIRE(kick(&p,&z,&g,h));
        drift(&p,&z,h);
        drift(&p,&z,-h);geometry(&p,&z,&g);
        REQUIRE(kick(&p,&z,&g,-h));
        drift(&p,&z,-h*.5);
        for(int i=1;i<p.n;i++){
            rev=fmax(rev,norm(dr(y.jac[i],z.jac[i]))/norm(loc(y.jac+i)));
            rev=fmax(rev,norm(dv(y.jac[i],z.jac[i]))/norm(vel(y.jac+i)));
        }
        for(int i=0;i<2;i++) rev=fmax(rev,norm(diff(z.spin[i],y.spin[i]))/norm(y.spin[i]));
        drift(&p,&y,h*1.47);
        synchronize(&p,&y,&f);
    }
    printf("source=%s N=%u accel_rel=%.6g spin_deriv_rel=%.6g inner_kick_rel=%.6g reversal=%.6g\n",name,s->N,err,serr,kerr,rev);
    // Absolute precision of the distant forces in the Cartesian reference is limited
    // by cancellation of the much larger A-b forces when forming the barycentre.
    REQUIRE(err<1.e-7 && serr<5.e-8 && kerr<1.e-8 && rev<1.e-12);
}
int main(int argc,char **argv){
    for(int j=0;j<2;j++){
        Initial in=read_initial(j);
        verify(in,NULL,"initial");
        P star=in.init[0],b=in.init[1];
        double m=b.m,r=b.r;
        in.init[1]=reb_particle_from_orbit(in.G,star,m,.034,.09,.7,2.,.9,1.3);
        in.init[1].r=r;
        verify(in,NULL,"compact");
    }
    for(int k=1;k<argc;k++){
        Anchor a=get_anchor(argv[k]);verify(a.data,a.spin,argv[k]);
    }
    return 0;
}
