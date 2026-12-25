// One branch per process. Time in Julian years, distances in au, masses in solar units.
#include "model.h"
#include <errno.h>
#include <sys/stat.h>
#include <signal.h>
#include <unistd.h>
#include <inttypes.h>

typedef struct {
    uint64_t magic, snapshots, steps;
    int j, gr, code, pair, inside, first_retro;
    double eps, Qp, t, started, cpu, wall, bs_step, next_trace;
    double times[13];
    double qmin, qcmin, emax, dmin, dmin_c, dmin_B, dmin_t, tidal_ratio_min;
    double obliq_max, obliq_first, a_first, e_first, end_stretch_start, duration, longest, first_exit;
    double E0, Lb0, max_dL, max_dE;
    V L0, spin[2];
    int64_t trace_bytes;
} State;
enum {C10, E4, E8, E9, E95, E99, Q06, Q03, FLIP, COMPACT, HJ, WIDE100, LOST100};
enum {ACTIVE, DISRUPT_A, DISRUPT_C, DISRUPT_B, STARS, ESCAPE, FAILED, IMPACT_A};
static const char *names[]={"active","disruption_A","disruption_c","disruption_B","stellar_encounter","escape","failed","impact_A"};
static State z;
static Initial init;
static Physics f;
static FILE *trace;
static char dir[600];
static int paused;
static double budget, follow, began, last_save, cpu_start, pause_dt, prior_dt;
static volatile sig_atomic_t interrupt;
static const double horizons[]={1e5,5e5,1e6,2e6,5e6,1e7,5e7,4e8};
static const uint64_t magic=0x4850374941531501ULL;

static void stop_soon(int sig){interrupt=sig;}
static double wall_now(void){
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC,&ts);
    return ts.tv_sec+ts.tv_nsec*1e-9;
}
static void path(char *buf,const char *leaf){
    REQUIRE(snprintf(buf,800,"%s/%s",dir,leaf)<800);
}
static FILE *open_in(const char *leaf,const char *mode){
    char buf[800]; path(buf,leaf); FILE *fp=fopen(buf,mode);
    if(!fp) perror(buf);
    REQUIRE(fp);
    return fp;
}
static void replace(const char *tmp,const char *name){
    char a[800],b[800]; path(a,tmp);path(b,name);
    REQUIRE(rename(a,b)==0);
}
static void observe(Sim *s,double *h, double *dl){
    *h=energy(s,&f);
    *dl=norm(diff(total_L(s,&f),z.L0));
    if(!isfinite(*h+*dl)) z.code=FAILED;
    z.max_dL=fmax(z.max_dL,*dl);
    z.max_dE=fmax(z.max_dE,fabs(*h-z.E0));
}
static void snapshot(Sim *s,const char *leaf,const char *reason){
    Orbit b=orbit_b(s),c=orbit_c(s);
    double en,dl; observe(s,&en,&dl);
    V hb=b.hvec, hc=c.hvec;
    double ob=angle(hb,*f.spin[0]);
    FILE *out=open_in("summary.tmp","w");
    fprintf(out,"j\tid\tphase\tB\tsource\tqc0\teps\tQp\tgr\tstate\treason\tpair\tyr\tsteps\ta\te\tq\tac\tec\tqc\tpsi\tmutual\tb_spin_angle\twA\twb\trdis\ttau_A\ttau_b");
    fprintf(out,"\tt_c10\tt_e40\tt_e80\tt_e90\tt_e95\tt_e99\tt_q06\tt_q03\tt_flip\tt_compact\tt_HJ\tt_wide100\tt_lost100");
    fprintf(out,"\tqmin\tqcmin\temax\tdmin\tdmin_c\tdmin_B\tt_dmin\tmin_d_over_dis\tpsi_max\tpsi_first\ta_first\te_first\tretro_first\tin_HJ\tcurrent_HJ_yr\ttotal_HJ_yr\tlongest_HJ_yr\tfirst_exit\tE0\tdE\tmax_abs_dE\tdL_L\tmax_dL_L\tmax_dL_Lb\tias_warnings\twall_s\tcpu_s\n");
    fprintf(out,"%d\t%d\t%d\t%d\t%d\t%.15g\t%.9g\t%.9g\t%d\t%s\t%s\t%d\t%.17g\t%" PRIu64,init.j,init.id,init.phase,init.wide,init.source,init.q0,z.eps,z.Qp,z.gr,names[z.code],reason,z.pair,s->t,s->steps_done);
    fprintf(out,"\t%.15g\t%.15g\t%.15g\t%.15g\t%.15g\t%.15g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g",b.a,b.e,b.a*(1-b.e),c.a,c.e,c.a*(1-c.e),ob,angle(hb,hc),angle(hb,*f.spin[1]),norm(*f.spin[0]),norm(*f.spin[1]),f.td,f.lag[0],f.lag[1]);
    for(int k=0;k<13;k++) fprintf(out,"\t%.17g",z.times[k]);
    fprintf(out,"\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.17g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%d\t%d",z.qmin,z.qcmin,z.emax,z.dmin,z.dmin_c,init.wide?z.dmin_B:-1.,z.dmin_t,z.tidal_ratio_min,z.obliq_max,z.obliq_first,z.a_first,z.e_first,z.first_retro,z.inside);
    double current=z.inside?s->t-z.end_stretch_start:0.;
    fprintf(out,"\t%.15g\t%.15g\t%.15g\t%.17g\t%.15g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%" PRIu64 "\t%.5f\t%.5f\n",current,z.duration+current,fmax(z.longest,current),z.first_exit,z.E0,en-z.E0,z.max_dE,dl/norm(z.L0),z.max_dL/norm(z.L0),z.max_dL/z.Lb0,s->ri_ias15.iterations_max_exceeded,z.wall,z.cpu);
    REQUIRE(!ferror(out) && fclose(out)==0);
    replace("summary.tmp",leaf);
}

static void save_sim(Sim *s,const char *name){
    char *buf=NULL; size_t n=0;
    reb_simulation_save_to_stream(s,&buf,&n);
    FILE *fp=open_in("sim.tmp","wb");
    REQUIRE(n>0 && fwrite(buf,1,n,fp)==n && fclose(fp)==0);
    free(buf);
    replace("sim.tmp",name);
}
static void save(Sim *s,const char *reason){
    double now=wall_now(),cpu=(double)clock()/CLOCKS_PER_SEC;
    z.wall+=now-began; z.cpu+=cpu-cpu_start; began=last_save=now; cpu_start=cpu;
    z.t=s->t; z.steps=s->steps_done; z.bs_step=s->ri_bs.dt_proposed;
    for(int i=0;i<2;i++) z.spin[i]=*f.spin[i];
    REQUIRE(!ferror(trace) && !fflush(trace));
    z.trace_bytes=ftello(trace);
    REQUIRE(z.trace_bytes>=0);
    z.snapshots++;
    save_sim(s,z.snapshots%2?"a.bin":"b.bin");
    snapshot(s,"latest.tsv",reason);
    FILE *fp=open_in("resume.tmp","wb");
    REQUIRE(fwrite(&z,sizeof(z),1,fp)==1 && fclose(fp)==0);
    replace("resume.tmp","resume.bin");
}
static void write_trace(Sim *s,int mask){
    Orbit b=orbit_b(s), c=orbit_c(s);
    double en,dl; observe(s,&en,&dl);
    fprintf(trace,"%.15g\t%d\t%.10g\t%.10g\t%.10g\t%.10g\t%.10g\t%.10g\t%.10g\t%.10g\t%.10g\t%.10g\t%.10g\t%.10g\t%.10g\t%.10g\t%.10g\t%.10g\t%.10g\t%.10g\t%.10g\t%.10g\t%.10g\t%.10g\t%.10g\t%.10g\n",
            s->t,mask,b.a,b.e,b.a*(1.-b.e),c.a,c.e,c.a*(1.-c.e),angle(b.hvec,c.hvec),angle(*f.spin[0],b.hvec),angle(*f.spin[1],b.hvec),
            norm(*f.spin[0]),norm(*f.spin[1]),b.d,norm(dr(s->particles[1],s->particles[2])),en-z.E0,dl/z.Lb0,
            b.inc,b.Omega,b.omega,c.inc,c.Omega,c.omega,z.dmin,z.qmin,z.qcmin);
}
static inline void first(int k,int ok,double t,int *mask){
    if(ok && z.times[k]<0.){z.times[k]=t; *mask|=1<<k;}
}
static int escapes(Sim *s){
    // Barycentric specific energy of b relative to the other bodies.
    P *p=s->particles;
    V x={0},v={0};
    double m=0.,pot=0.,extent=0.;
    P origin={0};
    for(unsigned i=0;i<s->N;i++) if(i!=1){
        x=plus(x,times(dr(p[i],origin),p[i].m));
        v=plus(v,times(dv(p[i],origin),p[i].m));
        m+=p[i].m;
        pot+=s->G*p[i].m/norm(dr(p[i],p[1]));
    }
    x=times(x,1./m);v=times(v,1./m);
    for(unsigned i=0;i<s->N;i++) if(i!=1) extent=fmax(extent,norm(diff(dr(p[i],origin),x)));
    V dx=diff(dr(p[1],origin),x),vel=diff(dv(p[1],origin),v);
    return norm(dx)>fmax(1e4,3*extent) && dot(dx,vel)>0. && .5*norm2(vel)>pot*(1.+p[1].m/m);
}

static void heartbeat(Sim *s){
    // REBOUND calls this again at each integration boundary.
    if(s->steps_done==z.steps && z.snapshots && s->t==z.t){
        // integrate() normally zeros dt_last_done. A resumed step needs the saved predictor.
        if(prior_dt>0.) s->dt_last_done=prior_dt;
        prior_dt=0.;
        return;
    }
    P *p=s->particles;
    double t=s->t, gm=s->G*(p[0].m+p[1].m);
    V x=dr(p[1],p[0]),v=dv(p[1],p[0]),h=cross(x,v);
    double d=norm(x), a=1./(2./d-norm2(v)/gm);
    double e=norm(diff(times(cross(v,h),1./gm),times(x,1./d))),q=norm2(h)/(gm*(1.+e));
    double mu=p[1].m/(p[0].m+p[1].m),gc=gm+s->G*p[2].m;
    V xc=diff(dr(p[2],p[0]),times(x,mu)),vc=diff(dv(p[2],p[0]),times(v,mu)),hc=cross(xc,vc);
    double ec=norm(diff(times(cross(vc,hc),1./gc),times(xc,1./norm(xc))));
    double qc=norm2(hc)/(gc*(1.+ec));
    const double dc=norm(dr(p[1],p[2]));
    const double dB=s->N==4?norm(dr(p[1],p[3])):INFINITY;
    double psi=angle(h,*f.spin[0]);
    int bound=a>0. && e<1.;
    if(!isfinite(t+s->dt+a+e+d+dc+q+qc+psi+norm(*f.spin[1])) || s->dt<=0. || !(norm(*f.spin[0])>0.)){
        z.code=FAILED; s->status=REB_STATUS_USER; return;
    }
    if(d<z.dmin){z.dmin=d; z.dmin_t=t;}
    z.dmin_c=fmin(z.dmin_c,dc); z.dmin_B=fmin(z.dmin_B,dB);
    z.tidal_ratio_min=fmin(z.tidal_ratio_min,d/f.td);
    if(bound){z.qmin=fmin(z.qmin,q);z.emax=fmax(z.emax,e);z.obliq_max=fmax(z.obliq_max,psi);}
    z.qcmin=fmin(z.qcmin,qc);
    if(d<f.td){z.code=d<p[0].r+p[1].r?IMPACT_A:DISRUPT_A;z.pair=1;}
    else if(dc<.1 && dc<2.*p[1].r*cbrt(p[2].m/p[1].m)){z.code=DISRUPT_C;z.pair=12;}
    else if(dB<.1 && dB<2.*p[1].r*cbrt(p[3].m/p[1].m)){z.code=DISRUPT_B;z.pair=13;}
    else if(d>5000. && escapes(s)) z.code=ESCAPE;
    for(unsigned i=0;i<s->N && !z.code;i++) if(i!=1){
        for(unsigned k=i+1;k<s->N;k++) if(k!=1 && norm2(dr(p[i],p[k]))<f.td*f.td){
            z.code=STARS; z.pair=(int)(10*i+k);
        }
    }
    int mask=0;
    first(C10,init.q0>10. && qc<10.,t,&mask);
    first(E4,bound && e>.4,t,&mask);
    first(E8,bound && e>.8,t,&mask);
    first(E9,bound && e>.9,t,&mask);
    first(E95,bound && e>.95,t,&mask);
    first(E99,bound && e>.99,t,&mask);
    first(Q06,bound && q<.06,t,&mask);
    first(Q03,bound && q<.03,t,&mask);
    first(FLIP,bound && psi>90.,t,&mask);
    first(COMPACT,bound && a<.1 && !z.code,t,&mask);
    int hot=bound && a<.1 && e<.1 && !z.code;
    first(HJ,hot,t,&mask);
    first(WIDE100,d>100.,t,&mask);
    first(LOST100,d>100. && e>=1.,t,&mask);
    if(hot && !z.inside){
        z.inside=1; z.end_stretch_start=t;
        if(mask&(1<<HJ)){z.obliq_first=psi;z.first_retro=psi>90.;z.a_first=a;z.e_first=e;}
    } else if(!hot && z.inside){
        z.inside=0;
        z.duration+=t-z.end_stretch_start;
        z.longest=fmax(z.longest,t-z.end_stretch_start);
        if(z.first_exit<0){z.first_exit=t; mask|=8192;}
    }
    if(mask || t>=z.next_trace || z.code){
        write_trace(s,mask);
        if(t>=z.next_trace) z.next_trace=t+(a<.2 && bound?100.:2000.);
    }
    if(mask&(1<<HJ)){
        save_sim(s,"first.bin");
        snapshot(s,"first.tsv","first");
    }
    if(mask&(1<<Q03)) save_sim(s,"close.bin");
    if(z.code){s->status=REB_STATUS_USER;return;}
    if(z.times[HJ]>=0. && t-z.times[HJ]>=follow && follow>0.){
        pause_dt=s->dt; paused=2; s->status=REB_STATUS_USER; return;
    }
    if((s->steps_done & 8191)==0 || interrupt){
        const double now=wall_now();
        if(interrupt || (budget>0 && now-z.started>=budget)){
            pause_dt=s->dt; paused=1; s->status=REB_STATUS_USER; return;
        }
        if(now-last_save>120.) save(s,"progress");
    }
}
int main(int argc,char **argv){
    if(argc!=9){
        fprintf(stderr,"usage: direct j folder end_yr extra_wall_seconds follow_yr epsilon Qp gr\n");
        return 2;
    }
    int j=atoi(argv[1]),gr=atoi(argv[8]);
    double end=atof(argv[3]),eps=atof(argv[6]),Qp=atof(argv[7]);
    budget=atof(argv[4]); follow=atof(argv[5]);
    REQUIRE(end>0 && eps>0 && Qp>=0 && gr>=-1 && gr<=1 && follow>=0 && budget>=0);
    REQUIRE(snprintf(dir,sizeof(dir),"%s/%03d",argv[2],j)<(int)sizeof(dir));
    init=read_initial(j);
    Sim *s=NULL;
    if(mkdir(dir,0755)==0){
        s=create_sim(&init);
        f=attach_model(s,init.mean_motion,eps,Qp,gr,NULL);
        z.magic=magic; z.j=j; z.eps=eps;z.Qp=Qp;z.gr=gr;
        z.pair=-1;z.first_exit=-1.;z.first_retro=-1;
        z.obliq_first=z.a_first=z.e_first=-1.;
        z.dmin=z.qmin=z.qcmin=z.dmin_c=z.dmin_B=z.tidal_ratio_min=INFINITY;
        for(int i=0;i<13;i++) z.times[i]=-1.;
        z.E0=energy(s,&f); z.L0=total_L(s,&f);
        z.Lb0=orbit_b(s).h*s->particles[0].m*s->particles[1].m/(s->particles[0].m+s->particles[1].m);
        trace=open_in("trace.tsv","w");
        fprintf(trace,"yr\tmask\ta\te\tq\tac\tec\tqc\tmutual\tpsi\tspin_b\twA\twb\td\tdc\tdE\tdL_Lb\tib\tOb\tw_b\tic\tOc\tw_c\tdmin\tqmin\tqcmin\n");
    }else{
        REQUIRE(errno==EEXIST);
        FILE *fp=open_in("resume.bin","rb");
        REQUIRE(fread(&z,sizeof(z),1,fp)==1 && fclose(fp)==0);
        REQUIRE(z.magic==magic && z.j==j && z.eps==eps && z.Qp==Qp && z.gr==gr);
        if(z.code || z.t>=end || (follow>0. && z.times[HJ]>=0. && z.t-z.times[HJ]>=follow)) return z.code==FAILED?3:0;
        char buf[800]; path(buf,z.snapshots%2?"a.bin":"b.bin");
        s=reb_simulation_create_from_file(buf,-1);
        REQUIRE(s && s->N==(unsigned)init.n && s->steps_done==z.steps && s->t==z.t && s->G==init.G);
        for(int i=0;i<init.n;++i) REQUIRE(s->particles[i].m==init.init[i].m && s->particles[i].r==init.init[i].r);
        f=attach_model(s,init.mean_motion,eps,Qp,gr,z.spin);
        s->ri_bs.dt_proposed=z.bs_step;
        if(z.t!=floor(z.t)) prior_dt=s->dt_last_done;
        trace=open_in("trace.tsv","r+");
        REQUIRE(fseeko(trace,0,SEEK_END)==0 && ftello(trace)>=z.trace_bytes);
        REQUIRE(ftruncate(fileno(trace),z.trace_bytes)==0 && fseeko(trace,z.trace_bytes,SEEK_SET)==0);
    }
    began=z.started=last_save=wall_now();cpu_start=(double)clock()/CLOCKS_PER_SEC;
    signal(SIGTERM,stop_soon); signal(SIGUSR1,stop_soon);
    s->heartbeat=heartbeat;
    s->exact_finish_time=1;
    while(s->t<end && !paused && !z.code){
        double goal=end;
        for(size_t k=0;k<sizeof(horizons)/sizeof(*horizons);k++)
            if(horizons[k]>s->t && horizons[k]<goal) goal=horizons[k];
        int rc=reb_simulation_integrate(s,goal);
        // Exact-finish mode restores the initial dt on a user stop. Retain the actual adaptive dt.
        if(paused) s->dt=pause_dt;
        if(rc!=REB_STATUS_SUCCESS && !(rc==REB_STATUS_USER && (z.code || paused))) z.code=FAILED;
        if(!paused && !z.code && fabs(goal-s->t)>1e-8) z.code=FAILED;
        const char *reason=z.code?"terminal":paused==2?"post_capture":paused?"budget":"age";
        write_trace(s,-1);
        save(s,reason);
        if(z.code) snapshot(s,"terminal.tsv","terminal");
        else if(!paused){
            char leaf[80]; snprintf(leaf,sizeof(leaf),"age%.0f.tsv",goal);
            snapshot(s,leaf,"age");
        }
        printf("j=%03d t=%.12g %s %s HJ=%.10g cpu=%.1f wall=%.1f\n",j,s->t,names[z.code],reason,z.times[HJ],z.cpu,z.wall);
        fflush(stdout);
    }
    REQUIRE(fclose(trace)==0);
    return z.code==FAILED?3:0;
}
