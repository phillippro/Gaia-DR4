// Separate direct continuation of an existing capture. Never edits the IAS15 data.
#include "compact.h"
#include <errno.h>
#include <signal.h>
#include <unistd.h>

typedef struct {
    uint64_t magic,steps,iterations;
    int resolution,j;
    double start,t,cpu_s,first,first_out,max_e,max_a,min_d,min_c,min_outer;
    double E0,Lb,max_L,lag_b;
    V L0;
    Phase y;
    int64_t bytes;
} Progress;
static const uint64_t identity=0x434f4d5041435401ULL;
static volatile sig_atomic_t stop;
static void interrupt_run(int sig){stop=sig;}
static double wall_now(void){
    struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);
    return ts.tv_sec+ts.tv_nsec*1.e-9;
}
static void record(Progress *x,const Params *p,Physics *f,FILE *fp,const char *reason){
    Orbit b=elements(p,&x->y,1), c=elements(p,&x->y,2);
    synchronize(p,&x->y,f);
    double E=energy(p->s,f);
    double dL=norm(diff(total_L(p->s,f),x->L0))/x->Lb;
    x->max_L=fmax(x->max_L,dL);
    double psi=angle(b.hvec,x->y.spin[0]),sb=angle(b.hvec,x->y.spin[1]);
    REQUIRE(isfinite(psi+E+dL+b.a+b.e+sb+c.a+c.e+x->max_e));
    fprintf(fp,"%.17g\t%s\t%d\t%d\t%" PRIu64 "\t%.5g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.17g\t%.6f\n",
        x->t,reason,x->j,x->resolution,x->steps,x->steps?(double)x->iterations/x->steps:0.,
        b.a,b.e,b.a*(1.-b.e),psi,sb,norm(x->y.spin[0]),norm(x->y.spin[1]),c.a,c.e,c.a*(1.-c.e),
        angle(b.hvec,c.hvec),x->min_d,x->min_c,x->min_outer,x->max_e,x->max_a,E-x->E0,dL,x->max_L,
        x->first_out,x->cpu_s);
    REQUIRE(!ferror(fp) && !fflush(fp));
}

static void checkpoint(Progress *x,FILE *fp,const char *state){
    char tmp[900];
    REQUIRE(snprintf(tmp,sizeof(tmp),"%s.tmp",state)<(int)sizeof(tmp));
    REQUIRE(!fflush(fp));
    x->bytes=ftello(fp);
    REQUIRE(x->bytes>=0);
    FILE *fd=fopen(tmp,"wb");
    REQUIRE(fd && fwrite(x,sizeof(*x),1,fd)==1 && !fclose(fd));
    REQUIRE(!rename(tmp,state));
}

// An unsafe step is never retained. The caller recovers the beginning of the block,
// retaining a reproducible state for a stricter integrator if a close approach occurs.
static int advance(Progress *x,const Params *p,double end){
    Phase *y=&x->y;
    Orbit b=elements(p,y,1);
    if(b.a<=0. || b.e>.22 || b.a>=.1 || b.a*(1.-b.e)<1.1*p->td) return 1;
    double bound=b.P*(1.-b.e)*sqrt((1.-b.e)/(1.+b.e))/x->resolution;
    const int64_t n=(int64_t)ceil((end-x->t)/bound);
    REQUIRE(n>0 && n<20000000);
    const double h=(end-x->t)/n;
    double d2min=x->min_d*x->min_d,c2min=x->min_c*x->min_c,B2min=x->min_outer*x->min_outer;
    const double d2safe=1.21*p->td*p->td;
    const double minsep2=64.*b.a*b.a;  // 8 inner semimajor axes
    drift(p,y,.5*h);
    for(int64_t i=0;i<n;i++){
        Geometry g;
        geometry(p,y,&g);
        V r=g.pos[1],v=vel(y->jac+1),L=cross(r,v);
        double d=sqrt(g.r2[1]),a=1./(2./d-norm2(v)/p->mu[1]);
        V ev=diff(times(cross(v,L),1./p->mu[1]),times(r,1./d));
        double e=sqrt(norm2(ev));
        if(!(g.r2[1]>d2safe && a>0. && a<.1 && e<.22 && a*(1.-e)>1.1*p->td)) return 1;
        if(g.r2[1]<d2min) d2min=g.r2[1];
        double c2=fmin(norm2(g.ac),norm2(g.bc));
        if(c2<c2min) c2min=c2;
        if(!(c2>minsep2)) return 2;
        if(p->n==4){
            const double B2=fmin(norm2(g.aB),fmin(norm2(g.bB),norm2(g.cB)));
            if(B2<B2min) B2min=B2;
            if(!(B2>minsep2)) return 3;
        }
        if(e>x->max_e) x->max_e=e;
        if(a>x->max_a) x->max_a=a;
        if(e>=.1 && x->first_out<0) x->first_out=x->t+(i+.5)*h;
        int iterations=kick(p,y,&g,h);
        if(!iterations) return 4;
        x->iterations+=(uint64_t)iterations;
        drift(p,y,i+1<n?h:.5*h);
    }
    b=elements(p,y,1);
    if(!(b.e<.22 && b.a>0. && b.a<.1 && b.a*(1.-b.e)>1.1*p->td)) return 1;
    x->min_c=sqrt(c2min);x->min_d=sqrt(d2min);x->min_outer=sqrt(B2min);
    x->steps+=n;x->t=end;
    return 0;
}

int main(int argc,char **argv){
    if(argc!=6){
        fprintf(stderr,"usage: compact anchor.txt output-prefix end-year samples-per-orbit wall-budget\n");
        return 2;
    }
    Anchor a=get_anchor(argv[1]);
    int m=atoi(argv[4]);
    double T=atof(argv[3]),budget=atof(argv[5]);
    REQUIRE(m>=8 && m<=128 && T>a.yr && a.inside && a.first>=0. && a.data.n>=3);
    char trace[800],state[800];
    REQUIRE(snprintf(trace,sizeof(trace),"%s.tsv",argv[2])<(int)sizeof(trace));
    REQUIRE(snprintf(state,sizeof(state),"%s.bin",argv[2])<(int)sizeof(state));
    Sim *s=create_sim(&a.data);
    Physics f=attach_model(s,a.data.mean_motion,a.epsilon,a.Qp,0,a.spin);
    Params p;
    Progress x={.j=a.data.j,.resolution=m,.magic=identity,.start=a.yr,.t=a.yr,.first=a.first,
                .first_out=-1.,.min_c=1.e30,.min_outer=1.e30,.lag_b=f.lag[1]};
    setup(s,&f,&p,&x.y);
    FILE *fp=NULL,*fd=fopen(state,"rb");
    if(fd){
        REQUIRE(fread(&x,sizeof(x),1,fd)==1 && fclose(fd)==0);
        REQUIRE(x.magic==identity && x.j==a.data.j && x.resolution==m && x.start==a.yr &&
                x.t>=x.start && x.first==a.first && x.lag_b==f.lag[1]);
        if(x.t>=T) return 0;
        fp=fopen(trace,"r+");
        REQUIRE(fp && !fseeko(fp,0,SEEK_END) && ftello(fp)>=x.bytes);
        REQUIRE(!ftruncate(fileno(fp),x.bytes) && !fseeko(fp,x.bytes,SEEK_SET));
    } else {
        REQUIRE(errno==ENOENT);
        fp=fopen(trace,"wx");REQUIRE(fp);
        fprintf(fp,"yr\treason\tj\tresolution\tsteps\tmean_iter\ta\te\tq\tpsi\tspin_b\twA\twb\tac\tec\tqc\tmutual\tdmin\tc_min\touter_min\temax\tamax\tdE\tdL_Lb\tmax_dL_Lb\tfirst_out\tcpu_s\n");
        Orbit b=elements(&p,&x.y,1);
        REQUIRE(b.a>0. && b.a<.1 && b.e<.1);
        x.max_e=b.e;x.max_a=b.a;x.min_d=b.d;
        x.min_c=fmin(norm(dr(s->particles[0],s->particles[2])),norm(dr(s->particles[1],s->particles[2])));
        if(p.n==4) for(int k=0;k<3;k++) x.min_outer=fmin(x.min_outer,norm(dr(s->particles[k],s->particles[3])));
        else x.min_outer=-1.;
        x.Lb=b.h*p.m[0]*p.m[1]/p.sum[1];
        x.E0=energy(s,&f);x.L0=total_L(s,&f);
        record(&x,&p,&f,fp,"anchor");
        checkpoint(&x,fp,state);
    }
    signal(SIGUSR1,interrupt_run);signal(SIGTERM,interrupt_run);
    double began=wall_now(),last=began,offset=x.cpu_s;
    clock_t before=clock();
    const double ages[]={a.first+1000.,a.first+5000.,a.first+10000.,1.e5,5.e5,1.e6,2.e6,5.e6,1.e7};
    const char *guards[]={"ok","guard_b","guard_c","guard_B","midpoint_failed"};
    while(x.t<T){
        const double cadence=x.t<a.first+10000.?100.:2000.;
        double end=fmin(T,(floor(x.t/cadence)+1.)*cadence);
        for(size_t k=0;k<sizeof(ages)/sizeof(ages[0]);k++) if(ages[k]>x.t && ages[k]<end) end=ages[k];
        double target=fmin(x.t+20.,end);
        Progress saved=x;
        int bad=advance(&x,&p,target);
        if(bad) x=saved;
        double now=wall_now();
        x.cpu_s=offset+(clock()-before)/(double)CLOCKS_PER_SEC;
        const int pause=stop || (budget>0 && now-began>=budget);
        const int done=x.t>=T;
        if(x.t==end || done || pause || bad || now-last>120.){
            const char *reason=bad?guards[bad]:done?"end":pause?"budget":"sample";
            record(&x,&p,&f,fp,reason);
            if(bad || done || pause || now-last>120.){
                checkpoint(&x,fp,state);
                printf("%s j=%03d t=%.12g n=%d steps=%" PRIu64 " wall=%.2f cpu=%.2f e_max=%.6g max_deltaL_Lb=%.5g\n",
                       reason,x.j,x.t,m,x.steps,now-began,x.cpu_s,x.max_e,x.max_L);
                fflush(stdout);
                last=now;
                if(bad || pause || done) break;
            }
        }
    }
    REQUIRE(!fclose(fp));
    return 0;
}
