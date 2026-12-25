/* Optional active set Newton search for small nonnegative mixtures.
   Inputs use the affine probabilities a + B x and amplitudes per 1000 stars.
   Python independently verifies feasibility and the global objective gap.
   Any unresolved fit uses the reference SciPy implementation. */
#include <math.h>
#include <stddef.h>
#define MAXP 12

static double evaluate(int n, int p, const double *a, const double *B,
                       const double *w, const double *x, double *g, double *H) {
    double score = 0.;
    if (g) {
        for (int j=0;j<p;++j) g[j]=0.;
        for (int j=0;j<p*p;++j) H[j]=0.;
    }
    for (int i=0; i<n; ++i) {
        const double *b=B+(size_t)i*p;
        double y=a[i];
        for (int j=0;j<p;++j) y+=b[j]*x[j];
        if (!(y>0.)) return -INFINITY;
        score+=w[i]*log(y);
        if (!g) continue;
        const double r=w[i]/y;
        for (int j=0;j<p;++j) {
            if (!b[j]) continue;
            const double v=r*b[j];
            g[j]+=v;
            for (int k=0;k<=j;++k) H[j*p+k]+=(v/y)*b[k];
        }
    }
    return score;
}

static int direction(int p, const double *H, const double *g,
                     const int *active, double *d) {
    double L[MAXP*MAXP]={0.};
    for (int i=0; i<p; ++i) {
        d[i]=0.;
        if (!active[i]) continue;
        for (int j=0;j<=i;++j) {
            if (!active[j]) continue;
            double a=H[i*p+j];
            for (int k=0;k<j;++k) a-=L[i*p+k]*L[j*p+k];
            if (i==j) {
                if (!(a>1.e-18)) return 0;
                L[i*p+i]=sqrt(a);
            } else L[i*p+j]=a/L[j*p+j];
        }
        d[i]=g[i];
        for (int j=0;j<i;++j) d[i]-=L[i*p+j]*d[j];
        d[i]/=L[i*p+i];
    }
    for (int i=p-1;i>=0;--i) if (active[i]) {
        for (int j=i+1;j<p;++j) d[i]-=L[j*p+i]*d[j];
        d[i]/=L[i*p+i];
    }
    return 1;
}

int active_max(int n,int p,const double *a,const double *B,const double *w,double *x) {
    if (n<=0 || p<=1 || p>MAXP || (p-1)%3) return 0;
    double H[MAXP*MAXP],g[MAXP],d[MAXP],trial[MAXP];
    int active[MAXP],evals=0;
    for (int it=0;it<48;++it) {
        double score=evaluate(n,p,a,B,w,x,g,H);
        ++evals;
        if (!isfinite(score)) return 0;
        int done=1;
        for (int j=0;j<p;++j) {
            active[j]=(x[j]>0. || g[j]>1.e-11);
            if (active[j] && fabs(g[j])>1.e-10) done=0;
        }
        if (done) return evals;
        for (int k=0;k<=p;++k) {
            if (!direction(p,H,g,active,d)) return 0;
            int restricted=0;
            for (int j=0;j<p;++j) {
                if (x[j]==0. && d[j]<0.) {
                    active[j]=0;
                    restricted=1;
                }
            }
            if (!restricted) break;
            if (k==p) return 0;
        }
        double step=1.,slope=0.;
        int last=-1;
        for (int j=0;j<p;++j) {
            if (d[j]<0. && -x[j]/d[j]<step) {
                step=-x[j]/d[j];
                last=j;
            }
            slope+=d[j]*g[j];
        }
        if (!(step>0.) || !(slope>0.)) return 0;
        int ok=0;
        for (int line=0;line<20;++line) {
            for (int j=0;j<p;++j) {
                trial[j]=(j==last && !line) ? 0. : fmax(0.,x[j]+step*d[j]);
            }
            double f=evaluate(n,p,a,B,w,trial,NULL,NULL);
            ++evals;
            if (f>=score+1.e-4*step*slope-1.e-11) {
                for (int j=0;j<p;++j) x[j]=trial[j];
                ok=1;
                break;
            }
            step*=.5;
        }
        if (!ok) return 0;
    }
    return 0;
}
