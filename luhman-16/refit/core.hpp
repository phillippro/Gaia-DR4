// Nonlinear resolved-binary fits with marginalised visit outliers.
// All times are Julian years from J2017.5. Variance parameters are in mas^2.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace l16 {
constexpr int MAX_N = 256, MAX_P = 21, NV = 4;
constexpr double TAU = 6.28318530717958647693;
constexpr double LO[] = {12., .001, -2., .3};
constexpr double HI[] = {60., .85, 3., 3.};
using Vec = std::array<double, MAX_P>;
using Series = std::array<double, MAX_N>;
using Wave = std::array<std::array<double, 4>, MAX_N>;

// Store the lower triangle. Scale-relative pivot test, no ridge penalty.
struct Matrix {
    Vec a[MAX_P];
    bool factor(int n) {
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j <= i; ++j) {
                double z = a[i][j];
                for (int k = 0; k < j; ++k) z -= a[i][k]*a[j][k];
                if (i != j) a[i][j] = z/a[j][j];
                else {
                    if (!(z > 1.e-13*a[i][i])) return false;
                    a[i][i] = std::sqrt(z);
                }
            }
        }
        return true;
    }
    void forward(double *x, int n) const {
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < i; ++j) x[i] -= a[i][j]*x[j];
            x[i] /= a[i][i];
        }
    }
    void solve(double *x, int n) const {
        forward(x,n);
        for (int i = n-1; i >= 0; --i) {
            for (int j = i+1; j < n; ++j) x[i] -= a[j][i]*x[j];
            x[i] /= a[i][i];
        }
    }
};

// Solve a box-constrained quadratic for a scoring step. At most the first
// four coordinates have bounds (P,e,Tp,q or the four noise variances).
inline bool direction(const Matrix &g, const Vec &b, const Vec &theta,
                      int n, int bounded, bool variance, Vec &d) {
    bool fixed[4] = {};
    d.fill(0.);
    for (int step = 0; step < 24; ++step) {
        Matrix f;
        int map[MAX_P], m=0;
        for (int i=0; i<n; ++i)
            if (i>=bounded || !fixed[i]) map[m++]=i;
        Vec z;
        for (int ii=0; ii<m; ++ii) {
            int i = map[ii];
            double t = b[i];
            for (int j=0; j<bounded; ++j)
                if (fixed[j]) t -= g.a[std::max(i,j)][std::min(i,j)]*d[j];
            z[ii] = t;
            for (int jj=0; jj<=ii; ++jj) f.a[ii][jj] = g.a[i][map[jj]];
        }
        if (!f.factor(m)) return false;
        f.solve(z.data(),m);
        int hit=-1;
        double fraction=1., dest=0.;
        for (int ii=0; ii<m; ++ii) {
            int i=map[ii];
            if (i>=bounded) break;
            double low=(variance?0.:LO[i])-theta[i];
            double high=(variance?1.e6:HI[i])-theta[i];
            if (z[ii] < low || z[ii] > high) {
                double edge=z[ii] < low ? low:high;
                double t=(edge-d[i])/(z[ii]-d[i]);
                if (t<=fraction) { hit=i; fraction=t; dest=edge; }
            }
        }
        for (int ii=0; ii<m; ++ii) d[map[ii]] += fraction*(z[ii]-d[map[ii]]);
        if (hit>=0) { d[hit]=dest; fixed[hit]=true; continue; }
        int release=-1;
        double worst=1.e-9;
        for (int i=0; i<bounded; ++i) if (fixed[i]) {
            double grad = b[i];
            for (int j=0; j<n; ++j) grad -= g.a[std::max(i,j)][std::min(i,j)]*d[j];
            if (theta[i]+d[i]>(variance?5.e5:(LO[i]+HI[i])*.5)) grad=-grad;
            if (grad>worst) { release=i; worst=grad; }
        }
        if (release<0) return true;
        fixed[release]=false;
    }
    return false;
}

struct Data {
    int n, base, nv;
    struct Row { int h, peer; double t, u, v, s2, design[5]; };
    Row rows[MAX_N];
    // Contiguous blocks. A precedes B, HST east precedes north.
    Data(int n_, const double *input, bool drift, bool independent):
            n(n_), base(drift?17:15), nv(independent?3:4) {
        if (n<20 || n>MAX_N) throw std::runtime_error("row count");
        bool hst=false;
        for (int i=0; i<n; ++i, input+=11) {
            Row &r=rows[i];
            r.h=int(input[0]); r.peer=int(input[1]); r.t=input[2];
            hst |= (r.h==2);
            r.u=input[3]; r.v=input[4]; r.s2=input[5]*input[5];
            std::copy(input+6,input+11,r.design);
            if (r.h<0 || r.h>2 || r.peer<0 || r.peer>=n || !(input[5]>0.))
                throw std::runtime_error("invalid row");
        }
        if (!hst) {
            if (drift) throw std::runtime_error("HST drift without HST");
            base=13;
        }
        for (int i=0; i<n; ++i) {
            const auto &r=rows[i], &p=rows[r.peer];
            if (p.peer!=i || std::abs(r.peer-i)>1 ||
                (r.h==2 && (p.h!=2 || i==r.peer || r.s2!=p.s2)) ||
                (r.h<2 && i!=r.peer && (r.h+p.h!=1 || (i<r.peer)!=(r.h==0))))
                throw std::runtime_error("invalid pairing");
        }
    }
    void wave(int h, double period, Wave &w) const {
        for (int i=0; i<n; ++i) {
            const Row &r=rows[i];
            double a=TAU*365.25*r.t/period;
            int k=r.h==2 ? (h==0?-1:1) : int(r.h==h);
            double c=k*std::cos(a), s=k*std::sin(a);
            w[i]={r.u*c,r.u*s,r.v*c,r.v*s};
        }
    }
};

struct State {
    Vec p{}, var{};  // A, B, HST, common Gaia
    double ll=-std::numeric_limits<double>::infinity();
    int iterations=0, status=0;
};

struct Work {
    Vec J[MAX_N]; // derivative of the predicted observation
    Series residual, diag, off, good;
    Matrix info;
    Vec score;
};

inline void predict(const Data &data, const State &st, const double *y,
                    const Wave *wave, Work &w) {
    const Vec &p=st.p;
    double P=p[0], e=p[1], tp=p[2], q=p[3], root=std::sqrt(1.-e*e);
    int npar=data.base+(wave?4:0);
    for (int i=0; i<data.n; ++i) {
        const auto &r=data.rows[i];
        const double M=TAU*(r.t-tp)/P;
        double E=M;
        for (int it=0; it<16; ++it) {
            double step=(E-e*std::sin(E)-M)/(1.-e*std::cos(E));
            E-=step;
            if (std::abs(step)<1.e-14) break;
            if (it==15) throw std::runtime_error("Kepler convergence");
        }
        const double c=std::cos(E), s=std::sin(E), x=c-e, z=root*s;
        bool hst=r.h==2;
        double k=hst?1.:(double(r.h)-q/(1.+q));
        Vec &j=w.J[i];
        std::copy(r.design,r.design+5,j.data()+4);
        j[9]=k*r.u*x; j[10]=k*r.u*z; j[11]=k*r.v*x; j[12]=k*r.v*z;
        j[13]=hst?r.u:0.; j[14]=hst?r.v:0.;
        if (data.base==17) { j[15]=j[13]*r.t; j[16]=j[14]*r.t; }
        if (wave) std::copy((*wave)[i].begin(),(*wave)[i].end(),j.data()+data.base);
        double pred=0.;
        for (int a=4; a<npar; ++a) pred+=p[a]*j[a];
        w.residual[i]=y[i]-pred;
        double U=r.u*p[9]+r.v*p[11], V=r.u*p[10]+r.v*p[12];
        double d=k*(-s*U+root*c*V)/(1.-e*c);
        j[0]=-d*M/P;
        j[1]=d*s-k*(U+V*e*s/root);
        j[2]=-d*TAU/P;
        j[3]=hst?0.:-(U*x+V*z)/((1.+q)*(1.+q));
    }
}

// For D_i = u_i u_i^T the covariance score is
// 0.5[(u_i^T C^-1 r)^2 - u_i^T C^-1 u_i]. The scoring metric uses the
// posterior mean complete-data information. Acceptance always uses the
// *observed* normalised log likelihood including all mixture components.
inline double likelihood(const Data &data, const State &st, Work &w) {
    const auto &v=st.var;
    w.score.fill(0.);
    for (int i=0; i<NV; ++i) w.info.a[i].fill(0.);
    constexpr double log2pi=1.83787706640934548;
    const double lp[]={std::log(.95),std::log(.05)};
    double ll=0.;
    for (int i=0; i<data.n; ) {
        const auto &a=data.rows[i];
        int j=a.peer;
        const auto &b=data.rows[j];
        bool pair=j!=i, hst=a.h==2;
        double m=hst?0.:v[3], r=w.residual[i], s=pair?w.residual[j]:0.;
        int count=pair&&!hst?4:2;
        double logp[4], xx[4], yy[4], xy[4];
        for (int l=0; l<count; ++l) {
            int bad1=l&1, bad2=hst?bad1:l>>1;
            double A=a.s2+v[a.h]+m+(hst?9.:900.)*bad1;
            double B=pair ? b.s2+v[b.h]+m+(hst?9.:900.)*bad2:1.;
            double D=A*B-(pair?m*m:0.);
            xx[l]=B/D; yy[l]=pair?A/D:0.; xy[l]=pair?-m/D:0.;
            logp[l]=lp[bad1]+(count==4?lp[bad2]:0.)-
                .5*((1+int(pair))*log2pi+std::log(D)+r*r*xx[l]+2*r*s*xy[l]+s*s*yy[l]);
        }
        double peak=*std::max_element(logp,logp+count), sum=0.;
        for (int l=0; l<count; ++l) { logp[l]=std::exp(logp[l]-peak); sum+=logp[l]; }
        ll+=peak+std::log(sum);
        w.diag[i]=w.off[i]=w.good[i]=0.;
        if (pair) w.diag[j]=w.good[j]=0.;
        for (int l=0; l<count; ++l) {
            double pr=logp[l]/sum, t=.5*pr;
            double x=xx[l], y=yy[l], z=xy[l], u=x*r+z*s, f=z*r+y*s;
            w.diag[i]+=pr*x; w.off[i]+=pr*z;
            if (!(l&1)) w.good[i]+=pr;
            if (pair) {
                w.diag[j]+=pr*y;
                if (!(l&(hst?1:2))) w.good[j]+=pr;
            }
            w.score[a.h]+=t*(u*u-x);
            w.info.a[a.h][a.h]+=t*x*x;
            if (pair) {
                w.score[b.h]+=t*(f*f-y);
                w.info.a[b.h][b.h]+=t*y*y;
                if (!hst) w.info.a[1][0]+=t*z*z;
                w.off[j]=w.off[i];
            }
            if (!hst && data.nv==4) {
                double d=x+y+2*z;
                w.score[3]+=t*((u+f)*(u+f)-d);
                w.info.a[3][3]+=t*d*d;
                w.info.a[3][a.h]+=t*(x+z)*(x+z);
                if (pair) w.info.a[3][b.h]+=t*(y+z)*(y+z);
            }
        }
        i=j+1;
    }
    // Keep the unused HST coordinate at zero in a Gaia-only fit. A unit
    // pivot with zero right-hand side removes it from the four-slot solve.
    if (data.base==13) w.info.a[2][2]=1.;
    return ll;
}

inline void normal(const Data &data, const Work &w, int npar, Matrix &g, Vec &b) {
    b.fill(0.);
    for (int i=0; i<npar; ++i) g.a[i].fill(0.);
    for (int i=0; i<data.n; ++i) {
        int j=data.rows[i].peer;
        const auto &x=w.J[i], &z=w.J[j];
        for (int a=0; a<npar; ++a) {
            double u=w.diag[i]*x[a]+w.off[i]*z[a];
            b[a]+=u*w.residual[i];
            for (int c=0; c<=a; ++c) g.a[a][c]+=u*x[c];
        }
    }
}

// Restore the best linear sky, orbit and signal coefficients conditionally
// at the proposed nonlinear position. Useful along the short-arc degeneracy.
inline void project(const Data &data, State &next, const Work &old,
                    const Work &trial, int npar) {
    Matrix g{};
    Vec b{};
    for (int i=0; i<data.n; ++i) {
        const int j=data.rows[i].peer;
        for (int a=4; a<npar; ++a) {
            double u=old.diag[i]*trial.J[i][a]+old.off[i]*trial.J[j][a];
            b[a-4]+=u*trial.residual[i];
            for (int k=4; k<=a; ++k) g.a[a-4][k-4]+=u*trial.J[i][k];
        }
    }
    if (!g.factor(npar-4)) throw std::runtime_error("singular conditional orbit");
    g.solve(b.data(),npar-4);
    for (int a=4; a<npar; ++a) next.p[a]+=b[a-4];
}

inline State fit(const Data &data, State start, const double *y, const Wave *wave,
                 Work &work, int maxit=200, double tol=2.e-7) {
    State now=start;
    if (data.nv==3) now.var[3]=0.;
    if (data.base==13) now.var[2]=0.;
    int npar=data.base+(wave?4:0);
    for (int k=npar; k<MAX_P; ++k) now.p[k]=0.;
    now.status=0;
    Work buffer;
    Work *w=&work,*trial=&buffer;
    predict(data,now,y,wave,*w);
    now.ll=likelihood(data,now,*w);
    for (int it=0; ; ++it) {
        now.iterations=it;
        Matrix g;
        Vec b,dp,dv;
        normal(data,*w,npar,g,b);
        if (!direction(g,b,now.p,npar,4,false,dp) ||
            !direction(w->info,w->score,now.var,data.nv,data.nv,true,dv))
            throw std::runtime_error("singular normal equations");
        double gain=0.;
        for (int k=0; k<npar; ++k) gain+=dp[k]*b[k];
        for (int k=0; k<data.nv; ++k) gain+=dv[k]*w->score[k];
        if (gain<tol) break;
        if (it>=maxit) { now.status=1; break; }
        bool accepted=false;
        for (double scale=1.; scale>1.e-8; scale*=.5) {
            State next=now;
            for (int k=0; k<npar; ++k) next.p[k]+=scale*dp[k];
            for (int k=0; k<data.nv; ++k) next.var[k]=std::max(0.,now.var[k]+scale*dv[k]);
            predict(data,next,y,wave,*trial);
            // Reproject only when curvature matters to the step.
            if (std::abs(scale*dp[0])>.04 || std::abs(scale*dp[2])>.01) {
                project(data,next,*w,*trial,npar);
                predict(data,next,y,wave,*trial);
            }
            next.ll=likelihood(data,next,*trial);
            if (next.ll>=now.ll+1.e-5*scale*gain) {
                now=next; std::swap(w,trial); accepted=true; break;
            }
        }
        if (!accepted) { now.status=2; break; }
    }
    if (w!=&work) {
        predict(data,now,y,wave,work);
        now.ll=likelihood(data,now,work);
    }
    if (!std::isfinite(now.ll)) throw std::runtime_error("invalid likelihood");
    return now;
}
} // namespace l16
