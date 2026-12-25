// Direct A+b, A+b+B controls for the initially exterior systems (no_c.md).
#include "model.h"
#include <inttypes.h>
static Physics f;
static double emax,qmin,tilt,amin,amax,dmin,t4,t9,th;
static const char *status;
static const double ages[]={100000.,500000.,1000000.,2000000.};

static void monitor(Sim *s){
    P *p=s->particles;
    V x=dr(p[1],p[0]), v=dv(p[1],p[0]), h=cross(x,v);
    double gm=s->G*(p[0].m+p[1].m);
    double d=norm(x), a=1./(2./d-norm2(v)/gm);
    double e=norm(diff(times(cross(v,h),1./gm),times(x,1./d)));
    double q=norm2(h)/(gm*(1.+e)),psi=angle(h,*f.spin[0]);
    REQUIRE(isfinite(e+a+d+psi) && s->dt>0. && norm(*f.spin[0])>0.);
    dmin=fmin(dmin,d);
    if(d<f.td) status="disruption_A";
    if(s->N==3 && norm(dr(p[1],p[2]))<2.*p[1].r*cbrt(p[2].m/p[1].m)) status="disruption_B";
    if(s->N==3 && norm(dr(p[0],p[2]))<f.td) status="stellar_encounter";
    if(a>0. && e<1.){
        emax=fmax(e,emax); qmin=fmin(q,qmin); tilt=fmax(psi,tilt);
        amin=fmin(a,amin); amax=fmax(a,amax);
        if(e>.4 && t4<0) t4=s->t;
        if(e>.9 && t9<0) t9=s->t;
        if(!status && a<.1 && e<.1 && th<0) th=s->t;
    } else if(d>100. && !status) status="unresolved_exit";
    if(status) s->status=REB_STATUS_USER;
}

int main(int argc,char **argv){
    REQUIRE(argc==3);
    Initial d=read_initial(atoi(argv[1]));
    double target=atof(argv[2]);
    REQUIRE(d.q0>10. && target>0. && target<=2000000.);
    P A=d.init[0],b=d.init[1],ab=reb_particle_com_of_pair(A,b);
    Sim *s=reb_simulation_create();
    s->G=d.G;
    reb_simulation_add(s,A);
    reb_simulation_add(s,b);
    double aB=-1.,eB=-1.,scale=-1.,deltaB=-1.;
    if(d.wide){
        P abc=reb_particle_com_of_pair(ab,d.init[2]);
        P B=d.init[3];
        Orbit ref=reb_orbit_from_particle(s->G,B,abc);
        V u=dr(B,abc),w=dv(B,abc);
        scale=sqrt((ab.m+B.m)/(abc.m+B.m));
        B.x=ab.x+u.x; B.y=ab.y+u.y; B.z=ab.z+u.z;
        B.vx=ab.vx+w.x*scale; B.vy=ab.vy+w.y*scale; B.vz=ab.vz+w.z*scale;
        reb_simulation_add(s,B);
        Orbit now=reb_orbit_from_particle(s->G,B,ab);
        aB=now.a;eB=now.e;
        deltaB=fmax(fabs(aB-ref.a)/ref.a,fabs(eB-ref.e));
        deltaB=fmax(deltaB,norm(diff(now.evec,ref.evec)));
        deltaB=fmax(deltaB,angle(now.hvec,ref.hvec)/DEG);
        deltaB=fmax(deltaB,norm(diff(u,dr(B,ab)))/norm(u));
        deltaB=fmax(deltaB,norm(diff(w,times(dv(B,ab),1./scale)))/norm(w));
        REQUIRE(fabs(aB-730.)<1.e-8 && fabs(eB-.7)<1.e-12 && deltaB<1.e-12);
    }
    reb_simulation_move_to_com(s);
    const double dx=norm(diff(dr(s->particles[1],s->particles[0]),dr(b,A)));
    const double dv0=norm(diff(dv(s->particles[1],s->particles[0]),dv(b,A)));
    REQUIRE(dx<1.e-12 && dv0<1.e-12 && s->N==2u+d.wide);
    Orbit o=orbit_b(s);
    REQUIRE(fabs(o.a-3.)<1.e-11 && o.e<1.e-12);
    f=attach_model(s,d.mean_motion,1.e-8,10000.,0,NULL);
    const V l0=total_L(s,&f);
    const double E0=energy(s,&f);
    t4=t9=th=-1.;
    qmin=dmin=amin=INFINITY;
    s->heartbeat=monitor;
    s->exact_finish_time=1;
    printf("j\tid\tphase\tB\tqc0\tage\tyr\tstate\teps\tQp\tgr\tB_a0\tB_e0\tv_scale\touter_error\tdx0\tdv0\ta\te\tpsi\temax\tqmin\tdmin\tamin\tamax\tpsi_max\tt_e40\tt_e90\tt_HJ\tdE_E\tdL_L\tsteps\twarnings\tcpu_s\n");
    for(int k=0;k<4;k++){
        double goal=fmin(target,ages[k]);
        int rc=reb_simulation_integrate(s,goal);
        REQUIRE((status && rc==REB_STATUS_USER)||(!status && rc==REB_STATUS_SUCCESS && s->t==goal));
        o=orbit_b(s);
        printf("%d\t%d\t%d\t%d\t%.15g\t%.15g\t%.17g\t%s\t1e-8\t10000\t0\t%.15g\t%.15g\t%.15g\t%.12g\t%.12g\t%.12g\t%.15g\t%.12g\t%.12g\t%.12g\t%.15g\t%.15g\t%.15g\t%.15g\t%.12g\t%.17g\t%.17g\t%.17g\t%.12g\t%.12g\t%" PRIu64 "\t%" PRIu64 "\t%.5f\n",
            d.j,d.id,d.phase,d.wide,d.q0,goal,s->t,status?status:"active",aB,eB,scale,deltaB,dx,dv0,
            o.a,o.e,angle(o.hvec,*f.spin[0]),emax,qmin,dmin,amin,amax,tilt,t4,t9,th,
            fabs((energy(s,&f)-E0)/E0),norm(diff(total_L(s,&f),l0))/norm(l0),
            s->steps_done,s->ri_ias15.iterations_max_exceeded,(double)clock()/CLOCKS_PER_SEC);
        fflush(stdout);
        if(status||goal==target) break;
    }
    return 0;
}
