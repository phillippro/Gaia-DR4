// Shared binary orbit with two independent HST plate origins.
// The earlier Keplerian predictor, Gaia likelihood and constrained linear
// solver remain unchanged. Cross-filter terms are kept in all normal equations.
#pragma once
#include "../refit/core.hpp"

namespace dual {
using l16::Vec;
using l16::Wave;
using l16::Matrix;
using l16::Work;
using l16::Series;
using l16::TAU;
using l16::MAX_N;
constexpr int BASE = 17, WIDTH = 34;
constexpr double EPOCH_SHIFT = 2.;  // J2017.5 time origin to J2015.5 HST pivot.

struct Model {
    l16::Data all, gaia;
    int n, ng, np, nh;
    double rho;
    Model(int n_, int ng_, const double *input, int drift, int shared, double corr):
        all(n_,input,false,false), gaia(ng_,input,false,false), n(n_), ng(ng_),
        np(BASE+4*drift), nh(2+shared), rho(corr) {
        if (ng>=n || (n-ng)%4 || gaia.base!=13 || !(rho>=0 && rho<1) ||
            (shared!=0 && shared!=1) || (drift!=0 && drift!=1))
            throw std::runtime_error("invalid joint sample");
        // Each visit is (I east,I north,V east,V north). The likelihood
        // couples the two axes via each filter flag, and like axes via covariance.
        for (int i=ng;i<n;i+=4) {
            for (int k=0;k<4;++k) {
                auto &r=all.rows[i+k];
                if (r.h!=2 || r.u!=1-k%2 || r.v!=k%2 || std::abs(r.t-all.rows[i].t)>.1/365.25)
                    throw std::runtime_error("HST pairing");
                r.peer=i+(k^2);
            }
        }
    }
};

struct State {
    Vec p{}, amp{}, var{};  // 21 mean parameters, four wave coefficients, six variances
    double ll=-std::numeric_limits<double>::infinity();
    int nit=0;
};

struct Scratch {
    Work w;
    Matrix hinfo;
    Vec hscore;
};

inline void predict(const Model &d,const State &s,const double *y,const Wave *x,Work &w) {
    l16::State old;
    std::copy_n(s.p.begin(),13,old.p.begin());
    l16::predict(d.all,old,y,nullptr,w);
    for (int i=0;i<d.n;++i) {
        auto &j=w.J[i];
        std::fill(j.begin()+13,j.begin()+d.np,0.);
        if (i>=d.ng) {
            const int k=13+(i-d.ng)%4;
            j[k]=1.;
            w.residual[i]-=s.p[k];
            if (d.np>BASE) {
                j[k+4]=d.all.rows[i].t+EPOCH_SHIFT;
                w.residual[i]-=s.p[k+4]*j[k+4];
            }
        }
        if (x) for(int a=0;a<4;++a) w.residual[i]-=s.amp[a]*(*x)[i][a];
    }
}

inline double likelihood(const Model &d,const State &s,Scratch &z) {
    auto &w=z.w;
    l16::State old;
    old.var[0]=s.var[0]; old.var[1]=s.var[1]; old.var[3]=s.var[2];
    double ll=l16::likelihood(d.gaia,old,w);
    z.hscore.fill(0.);
    for (int k=0;k<3;++k) z.hinfo.a[k].fill(0.);
    constexpr double log2pi=1.83787706640934548;
    const double lp[]={std::log(.95),std::log(.05)};
    for (int i=d.ng;i<d.n;i+=4) {
        const double si=d.all.rows[i].s2, sv=d.all.rows[i+2].s2;
        const double common=d.nh==3?s.var[5]:0.;
        const double cross=common+d.rho*std::sqrt(si*sv);
        const double e=w.residual[i],n=w.residual[i+1];
        const double u=w.residual[i+2],v=w.residual[i+3];
        const double rr=e*e+n*n, qq=u*u+v*v, rq=e*u+n*v;
        double px[4],py[4],pz[4],l[4];
        for (int k=0;k<4;++k) {
            const int b=k&1,c=k>>1;
            const double a=si+s.var[3]+common+9.*b;
            const double g=sv+s.var[4]+common+9.*c;
            const double det=a*g-cross*cross;
            if (!(det>0)) throw std::runtime_error("HST covariance");
            px[k]=g/det; py[k]=a/det; pz[k]=-cross/det;
            l[k]=lp[b]+lp[c]-2*log2pi-std::log(det)
                -.5*(px[k]*rr+py[k]*qq+2*pz[k]*rq);
        }
        const double peak=*std::max_element(l,l+4);
        double sum=0.;
        for(double &val:l) { val=std::exp(val-peak); sum+=val; }
        ll+=peak+std::log(sum);
        double a=0.,b=0.,c=0.,gi=0.,gv=0.;
        for (int k=0;k<4;++k) {
            const double t=l[k]/sum, x=px[k], y=py[k], h=pz[k];
            a+=t*x; b+=t*y; c+=t*h;
            if (!(k&1)) gi+=t;
            if (!(k&2)) gv+=t;
            // Each variance derivative is rank one in filter space for
            // each of two axes. Both axes share the same latent flags.
            const double p0=x*e+h*u, p1=x*n+h*v, q0=h*e+y*u, q1=h*n+y*v;
            z.hscore[0]+=t*(.5*(p0*p0+p1*p1)-x);
            z.hscore[1]+=t*(.5*(q0*q0+q1*q1)-y);
            z.hinfo.a[0][0]+=t*x*x; z.hinfo.a[1][1]+=t*y*y;
            z.hinfo.a[1][0]+=t*h*h;
            if (d.nh==3) {
                const double m=x+y+2*h;
                z.hscore[2]+=t*(.5*((p0+q0)*(p0+q0)+(p1+q1)*(p1+q1))-m);
                z.hinfo.a[2][0]+=t*(x+h)*(x+h);
                z.hinfo.a[2][1]+=t*(y+h)*(y+h);
                z.hinfo.a[2][2]+=t*m*m;
            }
        }
        for (int j=i;j<i+2;++j) {
            w.good[j]=gi; w.good[j+2]=gv;
            w.diag[j]=a; w.diag[j+2]=b; w.off[j]=w.off[j+2]=c;
        }
    }
    if(!std::isfinite(ll)) throw std::runtime_error("invalid log likelihood");
    return ll;
}

inline double variance_step(const Model &d,const State &s,const Scratch &z,Vec &dv) {
    double score=0.;
    for (int dataset=0;dataset<2;++dataset) {
        const int k=3*dataset, n=dataset?d.nh:3;
        int ix[]={0,1,dataset?2:3};
        const Matrix &src=dataset?z.hinfo:z.w.info;
        const Vec &grad=dataset?z.hscore:z.w.score;
        Vec v{},b{},step;
        Matrix g;
        for(int a=0;a<n;++a) {
            v[a]=s.var[k+a]; b[a]=grad[ix[a]];
            for(int j=0;j<=a;++j) g.a[a][j]=src.a[ix[a]][ix[j]];
        }
        if(!l16::direction(g,b,v,n,n,true,step)) throw std::runtime_error("variance solve");
        for(int a=0;a<n;++a) {dv[k+a]=step[a]; score+=b[a]*step[a];}
    }
    return score;
}

// Remove the four signal columns first. The remaining 17 or 21 mean
// coefficients fit the same bounded solver as the single-filter model.
inline double mean_step(const Model &d,const State &s,const Work &w,const Wave *x,
                        Vec &dp,Vec &da) {
    Matrix g,l;
    Vec b,r{};
    l16::normal(d.all,w,d.np,g,b);
    double improvement=0.;
    double t[4][21]={};
    if(x) {
        for (int a=0;a<4;++a) l.a[a].fill(0.);
        for (int i=0;i<d.n;++i) {
            const int j=d.all.rows[i].peer;
            for(int a=0;a<4;++a) {
                const double f=w.diag[i]*(*x)[i][a]+w.off[i]*(*x)[j][a];
                for(int k=0;k<d.np;++k) t[a][k]+=f*w.J[i][k];
                for(int k=0;k<=a;++k) l.a[a][k]+=f*(*x)[i][k];
                r[a]+=f*w.residual[i];
            }
        }
        if(!l.factor(4)) throw std::runtime_error("singular planet design");
        l.forward(r.data(),4);
        for (int a=0;a<4;++a) {
            for (int i=0;i<d.np;++i) {
                for(int j=0;j<a;++j) t[a][i]-=l.a[a][j]*t[j][i];
                t[a][i]/=l.a[a][a];
                b[i]-=t[a][i]*r[a];
                for(int j=0;j<=i;++j) g.a[i][j]-=t[a][i]*t[a][j];
            }
            improvement+=r[a]*r[a];
        }
    }
    if (!l16::direction(g,b,s.p,d.np,4,false,dp)) throw std::runtime_error("binary solve");
    for (int a=0;a<d.np;++a) improvement+=b[a]*dp[a];
    if(x) {
        for(int a=3;a>=0;--a) {
            double v=r[a];
            for(int j=0;j<d.np;++j) v-=t[a][j]*dp[j];
            for(int j=a+1;j<4;++j) v-=l.a[j][a]*da[j];
            da[a]=v/l.a[a][a];
        }
    }
    return improvement;
}

// Conditional projection for curved steps in the short outer arc.
inline void project(const Model &d,State &s,const Work &old,const Work &trial,const Wave *x) {
    const int m=d.np-4+(x?4:0);
    Matrix g{};
    Vec b{},a{},peer{};
    for (int i=0;i<d.n;++i) {
        int j=d.all.rows[i].peer;
        std::copy_n(trial.J[i].begin()+4,d.np-4,a.begin());
        std::copy_n(trial.J[j].begin()+4,d.np-4,peer.begin());
        if(x) {
            std::copy_n((*x)[i].begin(),4,a.begin()+d.np-4);
            std::copy_n((*x)[j].begin(),4,peer.begin()+d.np-4);
        }
        for (int k=0;k<m;++k) {
            const double v=old.diag[i]*a[k]+old.off[i]*peer[k];
            b[k]+=v*trial.residual[i];
            for(int l=0;l<=k;++l) g.a[k][l]+=v*a[l];
        }
    }
    if(!g.factor(m)) throw std::runtime_error("projection");
    g.solve(b.data(),m);
    for(int k=4;k<d.np;++k) s.p[k]+=b[k-4];
    if(x) for(int k=0;k<4;++k) s.amp[k]+=b[d.np-4+k];
}

inline State fit(const Model &d,State s,const double *y,const Wave *x,Scratch &z,
                 double tol=2.e-7) {
    if(d.nh==2) s.var[5]=0.;
    if(!x) s.amp.fill(0.);
    Scratch temp;
    Scratch *w=&z,*trial=&temp;
    predict(d,s,y,x,w->w);
    s.ll=likelihood(d,s,*w);
    for(int it=0;;++it) {
        s.nit=it;
        Vec dp{},da{},dv{};
        const double gain=mean_step(d,s,w->w,x,dp,da)+variance_step(d,s,*w,dv);
        if(gain<tol) break;
        if(it>=40000) throw std::runtime_error("fit iteration limit");
        bool ok=false;
        for(double a=1.;a>1.e-9;a*=.5) {
            State u=s;
            for(int j=0;j<d.np;++j) u.p[j]+=a*dp[j];
            for(int j=0;j<3+d.nh;++j) u.var[j]=std::max(0.,s.var[j]+a*dv[j]);
            if(x) for(int j=0;j<4;++j) u.amp[j]+=a*da[j];
            predict(d,u,y,x,trial->w);
            if(std::abs(a*dp[0])>.04 || std::abs(a*dp[2])>.01) {
                project(d,u,w->w,trial->w,x);
                predict(d,u,y,x,trial->w);
            }
            u.ll=likelihood(d,u,*trial);
            if(u.ll>=s.ll+1.e-5*a*gain) {s=u;std::swap(w,trial);ok=true;break;}
        }
        if(!ok) throw std::runtime_error("line search");
    }
    if(w!=&z) { predict(d,s,y,x,z.w);s.ll=likelihood(d,s,z); }
    return s;
}
} // namespace dual
