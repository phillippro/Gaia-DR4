/* Two independent reflex orbits plus optional short-period RV sine/cosine.
 * The grid columns hold velocity and along-scan offsets from a wide binary.
 * The single-orbit library supplies the precision-weighted normal equations.
 */
#include "../likelihood.c"

typedef struct { Orbit o; double ci,sn,cn,amp; } Signal;

static Signal signal_from(const double *p) {
    Orbit o=orbit(p);
    Signal a={o,p[5],sin(p[6]),cos(p[6]),
              p[4]*p[0]*86400.*o.b/(TAU*AU*sqrt(1.-p[5]*p[5]))};
    return a;
}
static inline double orbit_al(const Signal *p, double t, double east,double north) {
    return scan(&p->o,t,east,north,p->ci,p->sn,p->cn,p->amp);
}
static inline double wide(const double *a,const double *b,int index,double u) {
    return a[index]+(b[index]-a[index])*u;
}

/* Outputs 4 integrated likelihood and penalized chi-square terms,
 * up to 6 linear RV coefficients, 6 sky coefficients and Hipparcos chi-square.
 * For five instruments there is no short sinusoid or binary. Slot 19 is jitter.
 */
void system_likelihood(int count,const double *xx,int norbit,int inst,int nrv,const double *rv,
                       int ng,const double *sky,int nh,const double *hip,
                       const double *W,const double *grid,double *out) {
    for (int k=0;k<count;k++) {
        const double *x=xx+20*k;
        double *z=out+17*k;
        Signal a=signal_from(x), b;
        if (norbit>1) b=signal_from(x+7);
        double grid_index=inst==5?0.:x[19];
        int i0=(int)grid_index,stride=nrv+ng+nh;
        const double *g0=grid+i0*stride, *g1=g0+stride;
        double f=grid_index-i0;
        Equations eq={0};
        int n=inst;
        if (inst!=5) {
            eq.g[inst][inst]=eq.g[inst+1][inst+1]=1.;
            n+=2;
        }
        for (int j=0;j<nrv;j++) {
            const double *q=rv+6*j;
            int i=(int)q[3];
            double v=q[2]+x[15+i]*x[15+i];
            double lin[DIM]={0};
            lin[i]=1.;
            if (inst!=5) { lin[inst]=q[4];lin[inst+1]=q[5]; }
            double y=q[1]-wide(g0,g1,j,f)-velocity(&a.o,q[0]);
            if (norbit>1) y-=velocity(&b.o,q[0]);
            add(&eq,n,lin,y,1./v);
            eq.ln+=log(v);
        }
        z[0]=solve(&eq,n,z+4);
        z[2]=eq.sum;
        if (!ng) continue;
        Equations ag={0};
        ag.g[5][5]=1.;
        for (int j=0;j<ng;j++) {
            const double *q=sky+9*j;
            double al=wide(g0,g1,nrv+j,f)+orbit_al(&a,q[0],q[3],q[5]);
            if (norbit>1) al+=orbit_al(&b,q[0],q[3],q[5]);
            double lin[6]={q[3],q[4],q[5],q[6],q[7]+al,q[8]};
            double v=q[2]+x[14]*x[14];
            add(&ag,6,lin,q[1],1./v);
            ag.ln+=log(v);
        }
        double old[2][6]={{0}};
        if(nh) {
            double h[2]={0.,0.};
            for (int j=0;j<nh;j++) {
                const double *q=hip+5*j;
                double al=wide(g0,g1,nrv+ng+j,f)+orbit_al(&a,q[0],q[1],q[2]);
                if (norbit>1) al+=orbit_al(&b,q[0],q[1],q[2]);
                h[0]+=q[3]*al; h[1]+=q[4]*al;
            }
            for (int j=0;j<2;j++) {
                const double *q=W+7*j;
                double *l=old[j];
                for(int r=0;r<4;r++) l[r]=q[r+1];
                l[4]=q[5]*h[0]+q[6]*h[1];
                add(&ag,6,l,q[0],1.);
            }
        }
        z[1]=solve(&ag,6,z+10);
        z[3]=ag.sum;
        if (nh) {
            for(int j=0;j<2;j++) {
                double r=W[7*j];
                for(int d=0;d<6;d++) r-=old[j][d]*z[10+d];
                z[16]+=r*r;
            }
        }
    }
}


/* Offset-marginalized likelihood for the HD 183263 sensitivity analysis.
 * This variant requires two orbits, no linear periodic term and no binary.
 * Return log ratios for 15 and 75 m/s, marginalizing over the identity
 * (prior 1/2 on no change and 1/(2*nrv) for each possible broad visit).
 */
void two_visit_ratios(int count, const double *xx, int nrv, const double *rv,
                      const double *fit, double *out) {
    const double width2[2]={225.,5625.};
    for (int k=0;k<count;k++) {
        const double *x=xx+20*k, *offset=fit+17*k+4;
        Orbit a=orbit(x), b=orbit(x+7);
        double total[5]={0.};
        for (int j=0;j<nrv;j++) {
            const double *q=rv+6*j;
            int i=(int)q[3];
            total[i]+=1./(q[2]+x[15+i]*x[15+i]);
        }
        double sum[2]={.5,.5}, maximum[2]={0.};
        const double penalty=log(2.*nrv);
        for (int j=0;j<nrv;j++) {
            const double *q=rv+6*j;
            int i=(int)q[3];
            double w=1./(q[2]+x[15+i]*x[15+i]);
            double r=w*(q[1]-velocity(&a,q[0])-velocity(&b,q[0])-offset[i]);
            double h=w*(1.-w/total[i]);
            for (int l=0;l<2;l++) {
                double f=1.+width2[l]*h;
                double d=.5*(r*r*width2[l]/f-log(f))-penalty;
                if (d>maximum[l]) {
                    sum[l]=sum[l]*exp(maximum[l]-d)+1.;
                    maximum[l]=d;
                } else {
                    sum[l]+=exp(d-maximum[l]);
                }
            }
        }
        for (int l=0;l<2;l++) out[2*k+l]=log(sum[l])+maximum[l];
    }
}
