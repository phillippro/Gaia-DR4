/* Single-threaded marginal likelihood for a dark Keplerian and optional inner RV signal.
 * Python checks dimensions, parameter ranges and finite inputs. All times are days.
 * Units for velocities, sky displacements and proper motions are m/s, mas, mas/yr.
 */
#include <math.h>
#include <stddef.h>

#define TAU 6.283185307179586476925286766559
#define AU 149597870700.
#define DIM 6

typedef struct {
    double e, n, tp, cw, sw, b, k;
} Orbit;

static Orbit orbit(const double *x) {
    Orbit o = {x[1], TAU/x[0], x[3], cos(x[2]), sin(x[2]), sqrt(1.-x[1]*x[1]), x[4]};
    return o;
}

static inline void xy(const Orbit *o, double t, double *c, double *s) {
    double m = (t-o->tp)*o->n;
    m -= TAU*nearbyint(m/TAU);
    double e=o->e, E=m+copysign(.85*e,m);
    for (int i=0; i<14; i++) {
        double a=sin(E), b=cos(E), f=E-e*a-m;
        if (fabs(f)<3.e-15) { *c=b; *s=a; return; }
        double d=1.-e*b;
        E -= f*d/(d*d-.5*e*a*f);
    }
    *c=cos(E);
    *s=sin(E);
}

static inline double velocity(const Orbit *o, double t) {
    double c,s;
    xy(o,t,&c,&s);
    return o->k*o->b*(o->b*o->cw*c-o->sw*s)/(1.-o->e*c);
}

static inline double scan(const Orbit *o,double t,double east,double north,
                          double ci,double sn,double cn,double amp) {
    double c,s;
    xy(o,t,&c,&s);
    double u=c-o->e,v=o->b*s, x=u*o->cw-v*o->sw, y=u*o->sw+v*o->cw;
    return amp*((east*sn+north*cn)*x+(east*cn-north*sn)*y*ci);
}

typedef struct {
    double g[DIM][DIM], y[DIM], sum, ln;
} Equations;

static inline void add(Equations *eq,int n,const double *a,double y,double w) {
    for (int i=0;i<n;i++) {
        double v=w*a[i];
        eq->y[i]+=v*y;
        for (int j=0;j<=i;j++) eq->g[i][j]+=v*a[j];
    }
    eq->sum+=y*y*w;
}

/* The determinant term integrates the linear coefficients at fixed variance.
 * Unit-normal nuisance priors use columns pre-scaled by their prior SD. */
static double solve(Equations *eq,int n,double *x) {
    double ln=eq->ln;
    for (int i=0;i<n;i++) {
        for (int j=0;j<=i;j++) {
            double a=eq->g[i][j];
            for (int k=0;k<j;k++) a-=eq->g[i][k]*eq->g[j][k];
            if (i==j) {
                if (!(a>0.)) return -INFINITY;
                eq->g[i][i]=sqrt(a);
                ln+=log(a);
            } else {
                eq->g[i][j]=a/eq->g[j][j];
                eq->y[i]-=eq->g[i][j]*eq->y[j];
            }
        }
        eq->y[i]/=eq->g[i][i];
        eq->sum-=eq->y[i]*eq->y[i];
    }
    for (int i=n-1;i>=0;i--) {
        double v=eq->y[i];
        for (int j=i+1;j<n;j++) v-=x[j]*eq->g[j][i];
        x[i]=v/eq->g[i][i];
    }
    return -.5*(eq->sum+ln);
}

/* Inputs were centred on the HGCA motion. The final two rows after Gaia
 * in the sky block are the prewhitened position constraints, if used.
 * Output rows contain 4 log likelihood / penalised sums, 5 velocities,
 * 6 sky coefficients. Fixed terms in the likelihood are omitted. */
void evaluate(int count,const double *xx,int inner,int nrv,const double *rv,
              int ng,const double *sky,int nh,const double *hip,
              const double *weights,double *output) {
    for (int k=0;k<count;k++) {
        const double *x=xx+16*k;
        double *z=output+15*k;
        Orbit o=orbit(x), b;
        if (inner) b=orbit(x+11);
        Equations eq={0};
        eq.g[3][3]=eq.g[4][4]=1.;
        for (int j=0;j<nrv;j++) {
            const double *q=rv+6*j;
            int instrument=(int)q[3];
            double jit=x[8+instrument],var=q[2]+jit*jit;
            double r=q[1]-velocity(&o,q[0])-(inner?velocity(&b,q[0]):0.);
            double a[5]={0.,0.,0.,q[4],q[5]};
            a[instrument]=1.;
            add(&eq,5,a,r,1./var);
            eq.ln+=log(var);
        }
        z[0]=solve(&eq,5,z+4);
        z[2]=eq.sum;
        if (!ng) continue;
        double ci=x[5],sn=sin(x[6]),cn=cos(x[6]);
        double amp=o.k*x[0]*86400.*o.b/(TAU*AU*sqrt(1.-ci*ci));
        Equations ag={0};
        ag.g[5][5]=1.;
        for (int j=0;j<ng;j++) {
            const double *q=sky+9*j;
            double al=scan(&o,q[0],q[3],q[5],ci,sn,cn,amp);
            double a[6]={q[3],q[4],q[5],q[6],q[7]+al,q[8]};
            double var=q[2]+x[7]*x[7];
            add(&ag,6,a,q[1],1./var);
            ag.ln+=log(var);
        }
        if (nh) {
            double h[2]={0.,0.};
            for (int j=0;j<nh;j++) {
                const double *q=hip+5*j;
                double v=scan(&o,q[0],q[1],q[2],ci,sn,cn,amp);
                h[0]+=q[3]*v;
                h[1]+=q[4]*v;
            }
            for (int j=0;j<2;j++) {
                const double *q=weights+7*j;
                double a[6]={q[1],q[2],q[3],q[4],q[5]*h[0]+q[6]*h[1],0.};
                add(&ag,6,a,q[0],1.);
            }
        }
        z[1]=solve(&ag,6,z+9);
        z[3]=ag.sum;
    }
}


/* Sensitivity model for a single wide companion, three independent offsets.
 * Integrate the location of at most one extra-noisy measurement exactly.
 * The prior odds are 1:1 for no outlier vs one uniformly chosen velocity.
 * Normalization and changes to the offset posterior both enter the ratio.
 */
void broad_visit(int count,const double *xx,int nrv,const double *rv,
                 const double *fit,double extra,double *delta) {
    for (int k=0;k<count;k++) {
        const double *x=xx+16*k, *offset=fit+15*k+4;
        Orbit o=orbit(x);
        double total[3]={0.,0.,0.};
        for (int j=0;j<nrv;j++) {
            const double *q=rv+6*j;
            int i=(int)q[3];
            total[i]+=1./(q[2]+x[8+i]*x[8+i]);
        }
        double sum=.5,maximum=0.;
        for (int j=0;j<nrv;j++) {
            const double *q=rv+6*j;
            int i=(int)q[3];
            double w=1./(q[2]+x[8+i]*x[8+i]);
            double r=w*(q[1]-velocity(&o,q[0])-offset[i]);
            double f=1.+extra*extra*w*(1.-w/total[i]);
            double d=.5*(r*r*extra*extra/f-log(f))-log(2.*nrv);
            if (d>maximum) {
                sum=sum*exp(maximum-d)+1.;
                maximum=d;
            } else {
                sum+=exp(d-maximum);
            }
        }
        delta[k]=log(sum)+maximum;
    }
}
