// Independent comparison of the isolated 1PN terms, including the outer orbits.
#include "work/allmass/src/compact.h"

static void check(Anchor a,const char *label){
    Initial *d=&a.data;
    Sim *s=create_sim(d);
    Physics f=attach_model(s,d->mean_motion,a.epsilon,a.Qp,1,a.spin);
    Params p;Phase y;
    setup(s,&f,&p,&y);
    double peak[4]={0},relative[4]={0};
    for(int sample=0;sample<128;sample++){
        synchronize(&p,&y,&f);
        P *pp=s->particles;
        for(int i=0;i<p.n;i++) pp[i].ax=pp[i].ay=pp[i].az=0.;
        f.gr->update_accelerations(s,f.gr,pp,p.n);
        P ref[4]={{0}};
        reb_particles_transform_inertial_to_jacobi_acc(pp,ref,pp,p.n,p.n);
        V v[4]={{0}},calc[4]={{0}};
        for(int i=1;i<p.n;i++) v[i]=vel(y.jac+i);
        Geometry g;
        geometry(&p,&y,&g);
        add_allmass(&g.field,&p,v,calc);
        for(int i=1;i<p.n;i++){
            V r=acc(ref+i);
            double err=norm(diff(calc[i],r));
            peak[i]=fmax(peak[i],err/norm(g.mono[i]));
            relative[i]=fmax(relative[i],err/norm(r));
        }
        drift(&p,&y,.173451*elements(&p,&y,1).P);
    }
    for(int i=1;i<p.n;i++){
        printf("1PN %s jacobi=%d frac_GR=%.8g frac_Kepler=%.8g\n",label,i,relative[i],peak[i]);
        REQUIRE(peak[i]<1.e-10 && relative[i]<1.e-5);
    }
}
int main(int argc,char **argv){
    REQUIRE(argc>=2);
    for(int i=1;i<argc;i++) check(get_anchor(argv[i]),argv[i]);
    return 0;
}
