// Initialize a distinct IAS15 segment with the original lags after a guard.
// The counters and diagnostics of this segment start at the handoff.
#define main direct_entry_point
#include "direct.c"
#undef main
#include "compact.h"

int main(int argc,char **argv){
    REQUIRE(argc==3);
    Anchor a=get_anchor(argv[1]);
    init=read_initial(a.data.j);
    REQUIRE(init.G==a.data.G && init.mean_motion==a.data.mean_motion && init.n==a.data.n);
    for(int i=0;i<init.n;i++) REQUIRE(init.init[i].m==a.data.init[i].m && init.init[i].r==a.data.init[i].r);
    REQUIRE(snprintf(dir,sizeof(dir),"%s/%03d",argv[2],init.j)<(int)sizeof(dir));
    REQUIRE(mkdir(dir,0755)==0);
    Sim *s=create_sim(&a.data);
    s->t=a.yr;
    f=attach_model(s,init.mean_motion,a.epsilon,a.Qp,0,a.spin);
    Orbit b=orbit_b(s);
    REQUIRE(b.a>0. && b.e<1. && a.first>0. && a.first<a.yr);
    s->dt=b.P/128.;
    z.magic=magic; z.j=init.j; z.eps=a.epsilon;z.Qp=a.Qp;z.gr=0;
    z.pair=-1;z.first_exit=-1.;z.first_retro=-1;
    z.obliq_first=z.a_first=z.e_first=-1.;
    z.dmin=z.qmin=z.qcmin=z.dmin_c=z.dmin_B=z.tidal_ratio_min=INFINITY;
    for(int i=0;i<13;i++) z.times[i]=-1.;
    z.times[HJ]=a.first;
    z.E0=energy(s,&f);z.L0=total_L(s,&f);
    z.Lb0=b.h*init.init[0].m*init.init[1].m/(init.init[0].m+init.init[1].m);
    trace=open_in("trace.tsv","w");
    fprintf(trace,"yr\tmask\ta\te\tq\tac\tec\tqc\tmutual\tpsi\tspin_b\twA\twb\td\tdc\tdE\tdL_Lb\tib\tOb\tw_b\tic\tOc\tw_c\tdmin\tqmin\tqcmin\n");
    began=z.started=last_save=wall_now();cpu_start=(double)clock()/CLOCKS_PER_SEC;
    heartbeat(s);
    REQUIRE(z.code==0 && z.inside==a.inside);
    save(s,"handoff");
    snapshot(s,"handoff.tsv","handoff");
    REQUIRE(!fclose(trace));
    return 0;
}
