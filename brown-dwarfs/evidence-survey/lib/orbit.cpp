// Physical joint likelihood. All RV units m/s, angular units mas, time in days (MJD).
#include <algorithm>
#include <cmath>
#include <vector>
#include <array>
#include <cassert>
#include <limits>
#include <cstddef>
namespace {
constexpr double TWOPI=6.283185307179586476925286766559,YR=365.25,AU=149597870700.,MJ=1047.35;
constexpr double INVALID=-1.e100;
inline double sq(double x) {return x*x;}
struct V3 {
    double x,y,z;
    V3 operator+(V3 b) const{return {x+b.x,y+b.y,z+b.z};}
    V3 operator-(V3 b) const{return {x-b.x,y-b.y,z-b.z};}
    V3 operator*(double a) const{return {x*a,y*a,z*a};}
    double dot(V3 b) const{return x*b.x+y*b.y+z*b.z;}
    double norm() const{return std::sqrt(this->dot(*this));}
};
// Solve u = dE - ec*sin(dE) + es*(1-cos(dE)) for position/velocity at anchor.
// ec=e*cos(E0), es=e*sin(E0). Use a Halley step with a safeguarded fallback.
inline void solve(double u,double ec,double es,double &s,double &c) {
    u-=TWOPI*std::nearbyint(u/TWOPI);
    double m=u-es;
    double q=ec*std::sin(m)-es*std::cos(m);
    double x=m+std::copysign(.81*(std::abs(ec)+std::abs(es)),q);
    double lo=m-1.,hi=m+1.;
    for(int k=0;k<55;++k) {
        s=std::sin(x);c=std::cos(x);
        double a=ec*s+es*c, b=ec*c-es*s;
        double f=x-m-a;
        if(std::abs(f)<2.e-15 || hi-lo<3.e-15)return;
        if(f>0.)hi=x;else lo=x;
        double g=1.-b;
        x-=f*g/(g*g-.5*f*a);
        if(x<lo || x>hi || !std::isfinite(x))x=.5*(lo+hi);
    }
}
struct State {
    V3 r,v; // au, au per Julian year
    double mu,a,inv,n,e,ec,es,r0;
    void from(const double *p,double plx){
        r={p[0]/plx,p[1]/plx,p[4]};v={p[2]/plx,p[3]/plx,p[5]};
    }
    bool init(double m,double amin,double amax) {
        mu=TWOPI*TWOPI*m;
        r0=r.norm();inv=2./r0-v.dot(v)/mu;
        if(!(inv>1./amax && inv<1./amin))return false;
        a=1./inv;n=std::sqrt(mu*inv)*inv;
        ec=1.-r0*inv;es=r.dot(v)/std::sqrt(mu*a);
        e=std::hypot(ec,es);
        return e<.98;
    }
    // p(a) ~ 1/a, p(e) ~ 2e. Delaunay phase volume in (r,v)
    // goes as mu^1.5 * a^0.5 * e da de dcosi dM dw dOmega.
    double logprior(double plx) const {return -1.5*std::log(mu*a)-4.*std::log(plx);}
    inline void get(double dt,double &x,double &y,double &vz) const{
        double s,c;
        solve(n*dt/YR,ec,es,s,c);
        double f=1.-a/r0*(1.-c),g=((1.-ec)*s+es*(1.-c))/n;
        x=f*r.x+g*v.x;y=f*r.y+g*v.y;
        double h=1./(1.-ec*c+es*s);
        vz=(-n*a/r0*s*h*r.z+(1.-(1.-c)*h)*v.z)*(AU/(86400.*YR));
    }
};
struct Inner {
    double p,m,e,ci,O,w,l,n,alpha,Ax,Bx,Ay,By,Az,Bz;
    bool A;
    void init(const double *x,bool stellar,double ma,double mb,double plx){
        A=stellar;
        p=std::exp(x[0]);m=std::exp(x[1])*(A?1.:mb);e=x[2];ci=x[3];O=x[4];w=x[5];l=x[6];
        n=TWOPI/p;double total=(A?ma:mb/MJ);
        alpha=plx*m/(total*MJ)*std::cbrt(total*sq(p/YR));
        double co=std::cos(O),so=std::sin(O),cw=std::cos(w),sw=std::sin(w);
        double beta=std::sqrt(1.-e*e),si=std::sqrt(1.-ci*ci);
        Ax=alpha*(so*cw+co*ci*sw);Bx=alpha*beta*(-so*sw+co*ci*cw);
        Ay=alpha*(co*cw-so*ci*sw);By=alpha*beta*(-co*sw-so*ci*cw);
        Az=-alpha/plx*n*AU/86400*si*sw;Bz=alpha/plx*n*AU/86400*si*cw*beta;
    }
    inline void get(double dt,double &x,double &y,double &vz) const {
        double s,c;
        solve(n*dt+l,e,0.,s,c);
        x=Ax*(c-e)+Bx*s;y=Ay*(c-e)+By*s;vz=(Az*s+Bz*c)/(1.-e*c);
    }
};
constexpr int N=2400,K=6;
struct Row {
    double t,v[5],y,s2,pf,phi;
    int id;
};
struct Img {
    double t,x,y,xx,xy,yy;
    int cam,body,twod;
};
struct Data {
    int ni,ng,nh,nr,nj,nc,known,dim,mode,ngr=1;
    double t0,ref,ma0,sma,hill_fraction=0.;
#ifdef BD_LOCATION
    int matched=0;
#endif
    Row ast[N],rv[N];
    Img im[128];
    double hi[512*512];
    std::vector<double> M;
    double bet[5];
#ifdef BD_MORE
#include "extended_image.h"
#endif
#ifdef BD_ACTIVITY
#include "activity.h"
#ifdef BD_BADNIGHT
#include "rv_mixture.h"
#endif
#endif
#ifdef BD_FRINGE
#include "fringe.h"
#endif
#ifdef BD_SURFACE
#include "surface.h"
#endif
    explicit Data(const double *x){
        ni=int(*x++);ng=int(*x++);nh=int(*x++);nr=int(*x++);nj=int(*x++);nc=int(*x++);
        known=int(*x++);mode=int(*x++);t0=*x++;ref=*x++;ma0=*x++;sma=*x++;
        // A negative option counts independent GRAVITY observing groups.
        if(mode<0){ngr=-mode;mode=0;assert(ngr<=nc);}
        dim=known?16:9;
        assert(ni<128 && ng+nh+nr+2*ni<N && nh<512 && nc<64);
        for(int i=0;i<ni;++i){
            Img &r=im[i];r.t=*x++;r.x=*x++;r.y=*x++;r.xx=*x++;r.xy=*x++;r.yy=*x++;
            r.cam=int(*x++);r.body=int(*x++);r.twod=int(*x++);
        }
        for(int i=0;i<ng+nh;++i){
            Row &a=ast[i];a.t=*x++;a.y=*x++;a.s2=*x++;a.pf=*x++;a.id=int(*x++);
            for(int j=0;j<5;++j)a.v[j]=*x++;
        }
        for(int j=0;j<nh*nh;++j)hi[j]=*x++;
        for(int i=0;i<nr;++i){
            Row &r=rv[i];r.t=*x++;r.y=*x++;r.s2=*x++;r.phi=*x++;r.id=int(*x++);
        }
        assert(*x==2234.);
        // Joint normal matrix of the Hipparcos astrometric nuisance parameters.
        M.resize(5*nh);
        for(int i=0;i<nh;++i)for(int j=0;j<=i;++j)
            for(int k=0;k<5;++k)M[5*i+k]+=hi[i*nh+j]*ast[ng+j].v[k];
    }
    // Returns physical wide prior up to constants shared by every hypothesis.
    double predict(const double *x,const char *hosts,double *z,double *meta) const {
        State b,c;
        const int u=known?12:6;
        double ma=x[u],mb=x[u+1],mc=known?x[14]:0,plx=x[dim-1];
#ifdef BD_MORE
        const double p_upper=250.,a_upper=400.;
#else
        const double p_upper=110.,a_upper=160.;
#endif
        if(!(ma>.35 && ma<2.2 && mb>3. && mb<125. && plx>5. && plx<p_upper))return INVALID;
        double total=ma+(mc+mb)/MJ,Q=mb/(total*MJ),q=mc/(ma*MJ+mc);
        b.from(x,plx);
        double logp=-.5*sq((ma-ma0)/sma)-std::log(mb);
        if(known){
            if(!(mc>1. && mc<40.))return INVALID;
            c.from(x+6,plx);
            if(!c.init(ma+mc/MJ,1.,8.))return INVALID;
            b.r=b.r-c.r*q;b.v=b.v-c.v*q;
            logp+=c.logprior(plx)-std::log(mc);
        }
        if(!b.init(total,2.,a_upper) || (known && b.a<c.a))return INVALID;
        logp+=b.logprior(plx);
        Inner d[3];int n=0;
        // The third slot permits a known inner orbit and one new signal on each side.
        for(;hosts[n];++n){
            if(n>=3)return INVALID;
            d[n].init(x+dim+n*7,hosts[n]=='A',ma,mb,plx);
            if(!std::isfinite(d[n].alpha))return INVALID;
#ifdef BD_LOCATION
            if(matched && !d[n].A){
                // SI units are not used here. Masses are solar for A, Jupiter for B.
                // Use a single B-fraction coordinate on every controlled endpoint.
                assert(hill_fraction==0.);
                double L=std::cbrt(ma*MJ*ma*MJ*mb);
                double lo=std::max(.001,.03/L),hi=std::min(.10,13./L);
                if(hi<=lo || d[n].m<lo*mb || d[n].m>hi*mb)return INVALID;
                logp+=std::log(std::log(100.)/std::log(hi/lo));
                if(matched==2){
                    double peri=b.a*(1.-b.e),den=1.+d[n].e;
                    double amax=.30*(known?c.a*(1.-c.e):peri)/den;
                    double bmax=.40*peri*std::cbrt(mb/(3.*(ma*MJ+mc)))/den;
                    double end=std::min(1000.,YR*std::sqrt(std::min(
                        amax*amax*amax/ma,bmax*bmax*bmax*MJ/mb)));
                    if(end<=10. || d[n].p>end)return INVALID;
                    logp+=std::log(std::log(100.)/std::log(end/10.));
                }
            }
#endif
            if(hill_fraction>0.){
                bool t=d[n].A;
                double dist=b.a*(1.-b.e);
                double amax=t?.30*(known?c.a*(1.-c.e):dist):
                    hill_fraction*dist*std::cbrt(mb/(3.*(ma*MJ+mc)));
                double total0=t?ma:mb/MJ;
                double bound=amax/(1.+d[n].e);
                double pmax=std::min(1000.,YR*std::sqrt(bound*bound*bound/total0));
                if(pmax<=10. || d[n].p>pmax)return INVALID;
                // Renormalize the conditional log-period density. Do not reward wide
                // systems just for admitting a larger interval of interior periods.
                logp+=std::log(std::log(100.)/std::log(pmax/10.));
            }
        }
        if(meta){
            meta[0]=b.a;meta[1]=b.e;meta[2]=known?c.a:0.;meta[3]=known?c.e:0.;
            meta[4]=ma;meta[5]=mb;meta[6]=mc;meta[7]=plx;
            // Preserve the original metadata layout for the first two orbits.
            // Recover a third orbit from the physical state itself, never from metadata.
            for(int l=0;l<std::min(n,2);++l){
                meta[8+3*l]=d[l].p;meta[9+3*l]=d[l].m;meta[10+3*l]=d[l].alpha;
            }
        }
        int nt=ni+ng+nh+nr;
        for(int i=0;i<nt;++i){
            bool img=i<ni,al=!img && i<ni+ng+nh;
            int j=i-ni,k=j-ng-nh;
            double t=img?im[i].t:(al?ast[j].t:rv[k].t);
            double xx,yy,vv;
            b.get(t-t0,xx,yy,vv);
            if(!img){xx*=-Q;yy*=-Q;vv*=-Q;}
            if(known){
                double X,Y,V;c.get(t-t0,X,Y,V);
                if(img && !im[i].body){xx=X;yy=Y;}
                else {double r=img?q:-q;xx+=r*X;yy+=r*Y;vv+=r*V;}
            }
            xx*=plx;yy*=plx;
            for(int l=0;l<n;++l){
                // Nonzero mode is solely a diagnostic experiment on a *common*
                // apparent orbit. The default (0) is the physical B orbit.
                // 1 Gaia, 2 Hipparcos, 4 stellar velocities, 8 relative c-A.
                if(!d[l].A && (!img || !im[i].body)){
                    int bit=img?8:(al?(j<ng?1:2):4);
                    if(!(mode&bit))continue;
                }
                double X,Y,V;d[l].get(t-ref,X,Y,V);
                if(img){xx+=X;yy+=Y;}
                else {xx-=X;yy-=Y;vv-=V;}
            }
            if(img){z[2*i]=xx;z[2*i+1]=yy;}
            else if(al)z[ni+i]=xx*ast[j].v[0]+yy*ast[j].v[1]+plx*ast[j].pf;
            else z[ni+i]=vv;
        }
        return logp;
    }
#ifdef BD_CONTAMINATION
#include "contamination.h"
#endif
    double image(const double *z,const double *s,double &logdet) const{
#ifdef BD_MORE
        if(!extended_cov.empty())return dense_image(z,s,logdet);
#endif
        double q=0.;logdet=0.;
        double R[64][5]={};
        for(int i=0;i<ni;++i){
            const Img &r=im[i];
            double floor2=sq(s[r.cam<ngr?0:1]);
            double x=z[2*i]-r.x,y=r.twod?z[2*i+1]-r.y:0.;
#ifdef BD_SURFACE
            // Explicit shifts for affected GRAVITY seasons, also for
            // Gaussian dates taken in the same observing season.
            if(int slot=displacement[r.cam]){
                const double *z0=s+6+nj+2*(slot-1);
                const double E=z[2*i]+s[4]*z0[0],N=z[2*i+1]+s[4]*z0[1];
                if(fields[i].v){
                    logdet-=2.*fields[i].logp(E,N,s[0]);
                    continue;
                }
                x=E-r.x;y=N-r.y;
            }
#endif
            double a=r.xx+floor2,b=r.twod?r.xy:0.,c=r.twod?r.yy+floor2:1.;
            double det=a*c-b*b;
            logdet+=std::log(det);
            double u=c/det,v=-b/det,w=r.twod?a/det:0.;
            double *p=R[r.cam];
            p[0]+=u;p[1]+=v;p[2]+=w;
            double dx=u*x+v*y,dy=v*x+w*y;
            p[3]+=dx;p[4]+=dy;
            q+=dx*x+dy*y;
        }
        for(int i=0;i<nc;++i){
            double *p=R[i],h=sq(s[i<ngr?4:5]);
#ifdef BD_SURFACE
            if(displacement[i])h=0.;
#endif
            double a=1.+h*p[0],c=1.+h*p[2],b=h*p[1],det=a*c-b*b;
            logdet+=std::log(det);
            q-=h*(c*sq(p[3])+a*sq(p[4])-2.*b*p[3]*p[4])/det;
        }
        return q;
    }
    inline static void r1(double R[K][K],const double *x,double w){
        for(int j=0;j<K;++j)for(int k=0;k<=j;++k)R[j][k]+=w*x[j]*x[k];
    }
#ifdef BD_COMPRESS
#include "compressed.h"
#endif
    double scan(const double *z,const double *s,double &logdet) const{
        double S[K][K]={};
        // Marginalize a single common offset per Gaia block in a single rank-one step.
        logdet=0.;const double g=sq(s[2]);
#ifdef BD_COMPRESS
        if(ndir>=0)normal(S,z,g,logdet);else
#endif
        for(int i=0;i<ng;){
            double b[K]={},w=0.;
            int id=ast[i].id;
            do {
                const Row &a=ast[i];
                double d=1./a.s2;
                double v[K]={a.v[0],a.v[1],a.v[2],a.v[3],a.v[4],z[i]-a.y};
                r1(S,v,d);
                w+=d;logdet+=std::log(a.s2);
                for(int j=0;j<K;++j)b[j]+=d*v[j];
                ++i;
            }while(i<ng && ast[i].id==id);
            double h=1.+w*g;
            r1(S,b,-g/h);
            logdet+=std::log(h);
        }
        double res[512];
        for(int i=0;i<nh;++i)res[i]=z[ng+i]-ast[ng+i].y;
#ifdef BD_COMPRESS
        if(hip)
#endif
        for(int i=0;i<nh;++i){
            double u=0.;const double *a=hi+i*nh;
            for(int j=0;j<=i;++j)u+=a[j]*res[j];
            logdet-=2.*std::log(a[i]);
            const double *m=M.data()+5*i;
            double v[K]={m[0],m[1],m[2],m[3],m[4],u};
            r1(S,v,1.);
        }
        // Schur complement after integrating over the 5 common, flat coefficients.
        for(int i=0;i<5;++i){
            logdet+=std::log(S[i][i]);
            for(int j=i+1;j<K;++j){
                double b=S[j][i]/S[i][i];
                for(int k=i+1;k<=j;++k)S[j][k]-=b*S[k][i];
            }
        }
        return S[5][5];
    }
    double radial(const double *z,const double *s,double &logdet)const{
#ifdef BD_ACTIVITY
#ifdef BD_BADNIGHT
        if(!rows.empty())return mixture_eval(z,s,logdet);
#else
        if(!rows.empty())return act_eval(z,s,logdet);
#endif
#endif
        // Scalar OU state-space model per instrument. Integrate its zero point.
        double q=0.;logdet=0.;
        for(int i=0;i<nr;){
            int id=rv[i].id;
            double v=sq(s[6+id]),r=v*s[3],w=v-r;
            double e=0.,b=0.,P=r;
            double uu=0.,uy=0.,yy=0.;
            do{
                const Row &a=rv[i];
                double d=a.phi;
                e*=d;b*=d;P=r+sq(d)*(P-r);
                double V=a.s2+w+P;
                double y=z[i]-a.y-e,u=1.-b;
                double g=P/V;
                e+=g*y;b+=g*u;P*=1.-g;
                logdet+=std::log(V);
                uu+=u*u/V;uy+=u*y/V;yy+=y*y/V;
                ++i;
            }while(i<nr && rv[i].id==id);
            q+=yy-uy*uy/uu;logdet+=std::log(uu);
        }
        return q;
    }
    double eval(const double *x,const char *hosts,const double *s,double *meta)const{
        double z[N];
        double p=predict(x,hosts,z,meta);
        if(p<=INVALID)return INVALID;
        double a,b,c;
        double i=image(z,s,a),h=scan(z+2*ni,s,b),v=radial(z+2*ni+ng+nh,s,c);
        double q=i+h+v;
        double L=p-.5*(q+a+b+c);
#ifdef BD_CONTAMINATION
        L+=change(z,s,nullptr);
#endif
#ifdef BD_FRINGE
        L+=fringe_delta(z,s,nullptr);
#endif
        if(meta){
            meta[14]=i;meta[15]=h;meta[16]=v;meta[17]=a;meta[18]=b;meta[19]=c;
            meta[20]=p;meta[21]=L;meta[22]=sq((meta[4]-ma0)/sma);
        }
        return std::isfinite(L)?L:INVALID;
    }
};
} // namespace
extern "C" {
#ifdef BD_SURFACE
    void add_field(Data *d,int i,const float *v,const double *p,int slot){d->field(i,v,p,slot);}
    double field_image(Data *d,const double *z,const double *s){double ld;double q=d->image(z,s,ld);return -.5*(q+ld);}
    double field_at(Data *d,int i,double x,double y,double s){return d->fields[i].logp(x,y,s);}
#endif
#ifdef BD_CONTAMINATION
    double inflated(Data *d,const double *z,const double *s,double *result){
        return d->change(z,s,result);
    }
#endif
#ifdef BD_FRINGE
    void add_fringe(Data *d,int k,int n,const double *p){d->add_night(k,n,p);}
    double select_fringe(Data *d,const double *z,const double *s,double *a){
        return d->fringe_delta(z,s,a);
    }
#endif
    Data *setup(const double *packed){return new Data(packed);}
    void release(Data *d){delete d;}
#ifdef BD_ACTIVITY
    void set_activity(Data *d,const double *p,int n){d->set_activity(p,n);}
#ifdef BD_BADNIGHT
    void contamination(Data *d,const double *p,int n){d->robust_rv(p,n);}
    double bad_probs(Data *d,const double *z,const double *s,double *parts,double *p) {
        double ld;return d->mixture_eval(z,s,ld,parts,p);
    }
#endif
    double by_instrument(Data *d,const double *z,const double *s,double *parts){
        double ld;return d->act_eval(z,s,ld,parts);
    }
#endif
#ifdef BD_MORE
    void set_ext_cov(Data *d,const double *p,int n){
        assert(d->ni*2==n && n<64);
        d->extended_cov.assign(p,p+n*n);
    }
#endif
#ifdef BD_LOCATION
#ifdef BD_COMPRESS
    void project(Data *d,int n,const double *a,const double *v,int keep){d->directions(n,a,v,keep!=0);}
#endif
    void set_intersection(Data *d,int i){assert(i>=0 && i<=2); d->matched=i;}
#endif
    void set_hill(Data *d,double f){assert(f>=0. && f<=1.);d->hill_fraction=f;}
    void link_motion(Data *d,int mask){assert(mask>=0 && mask<16);d->mode=mask;}
    double single(const Data *d,const double *x,const char *h,const double *s,double *meta){
        return d->eval(x,h,s,meta);
    }
    double prediction(const Data *d,const double *x,const char *h,double *z,double *meta){
        return d->predict(x,h,z,meta);
    }
    void many(const Data *d,int n,int step,int signalend,const double *x,const char *h,double *score,double *meta){
        for(int i=0;i<n;++i){
            const double *p=x+i*step;
            score[i]=d->eval(p,h,p+signalend,meta?meta+i*23:nullptr);
        }
    }
}

// Conditional, heavy-tailed proposal for the wide state, corrected by its exact Jacobian.
// Other observations fix a scale only. The target is always Data::eval with all terms.
namespace {
constexpr int WMAX=16;
struct Proposal{
    const Data *d;
    double x0[WMAX]={},R[WMAX][WMAX]={},G[WMAX][WMAX]={},b[WMAX]={},xw[256][WMAX]={},y[256];
    double logL=0.;
    int w;
    explicit Proposal(const Data *data,const double *p):d(data),w(data->dim){
        for(int i=0;i<w;++i)x0[i]=*p++;
        for(int i=0;i<w;++i)for(int j=0;j<w;++j)R[i][j]=*p++;
        for(int i=0;i<w;++i)for(int j=0;j<w;++j)G[i][j]=*p++;
        for(int i=0;i<w;++i)b[i]=*p++;
        for(int i=0;i<2*d->ni;++i)for(int j=0;j<w;++j)xw[i][j]=*p++;
        for(int i=0;i<2*d->ni;++i)y[i]=*p++;
        logL=*p++;assert(*p==7432.);
    }
    // Transform independent unit uniforms to a wide orbit conditional on the inner orbits.
    double apply(const double *u,const char *h,const double *s,double *out,double scale)const{
        double M[WMAX][WMAX]={},t[WMAX]={},v[WMAX],mu[WMAX];
        for(int i=0;i<w;++i){for(int j=0;j<=i;++j)M[i][j]=G[i][j];t[i]=b[i];}
        int n=0;Inner z[3];const double *m=x0+(d->known?12:6);
        for(;h[n];++n){
            if(n>=3)return INVALID;
            z[n].init(u+w+7*n,h[n]=='A',m[0],m[1],x0[w-1]);
        }
        // Accumulate independent covariance and integrate common camera terms analytically.
        double grp[64][2][WMAX+1]={},C[64][3]={};
        for(int i=0;i<d->ni;++i){
            const Img &a=d->im[i];int k=a.cam;
            double e=y[2*i],f=y[2*i+1];
            for(int j=0;j<n;++j){
                if(!z[j].A && !a.body)continue;
                double X,Y,V;z[j].get(a.t-d->ref,X,Y,V);
                e+=X;f+=Y;
            }
            double g=sq(s[k<d->ngr?0:1]);
            double r=a.xx+g,p=a.twod?a.xy:0.,q=a.twod?a.yy+g:1.;
            double det=r*q-p*p;
            double E=q/det,F=-p/det,H=a.twod?r/det:0.;
            double *c=C[k];c[0]+=E;c[1]+=F;c[2]+=H;
            const double *U=xw[i*2],*V=xw[i*2+1];
            double *B=grp[k][0],*D=grp[k][1];
            for(int j=0;j<w;++j){
                double l=E*U[j]+F*V[j],o=F*U[j]+H*V[j];
                t[j]+=l*e+o*f;
                for(int l0=0;l0<=j;++l0)M[j][l0]+=l*U[l0]+o*V[l0];
                B[j]+=l;D[j]+=o;
            }
            B[w]+=E*e+F*f;D[w]+=F*e+H*f;
        }
        for(int j=0;j<d->nc;++j){
            double *c=C[j];double g=sq(s[j<d->ngr?4:5]);
            double a=1.+g*c[0],b=g*c[1],e=1.+g*c[2],f=g/(a*e-b*b);
            double *B=grp[j][0],*D=grp[j][1];
            for(int i=0;i<w;++i){
                double v1=f*(e*B[i]-b*D[i]),v2=f*(a*D[i]-b*B[i]);
                for(int k=0;k<=i;++k)M[i][k]-=v1*B[k]+v2*D[k];
                t[i]-=v1*B[w]+v2*D[w];
            }
        }
        double jac=logL;
        for(int j=0;j<w;++j){
            for(int i=0;i<=j;++i){
                double r=M[j][i];
                for(int k=0;k<i;++k)r-=M[j][k]*M[i][k];
                if(i==j){if(!(r>0.))return INVALID;M[j][i]=std::sqrt(r);}
                else M[j][i]=r/M[i][i];
            }
            double q=-t[j];
            for(int k=0;k<j;++k)q-=M[j][k]*mu[k];
            mu[j]=q/M[j][j];
            double a=2.*u[j]-1.,d2=(1.-a)*(1.+a);
            if(d2<=0.)return INVALID;
            v[j]=mu[j]+scale*a/std::sqrt(d2);
            jac+=std::log(2.*scale/M[j][j])-1.5*std::log(d2);
        }
        for(int j=w-1;j>=0;--j){
            for(int k=j+1;k<w;++k)v[j]-=M[k][j]*v[k];
            v[j]/=M[j][j];
        }
        for(int j=0;j<w;++j){
            double p=x0[j];
            for(int k=0;k<w;++k)p+=R[j][k]*v[k];
            out[j]=p;
        }
        for(int j=w;j<w+7*n;++j)out[j]=u[j];
        return jac;
    }
};
} // namespace
extern "C" {
    Proposal *prepare(Data *d,const double *p){return new Proposal(d,p);}
    void freeprop(Proposal *d){delete d;}
    double propose(Proposal *d,const double *u,const char *h,const double *s,double *x,double scale){
        return d->apply(u,h,s,x,scale);
    }
    void evaluate(Proposal *d,int n,int cols,int end,const double *rows,const char *h,double scale,double *L,double *out){
        double tmp[WMAX+21];
        for(int i=0;i<n;++i){
            const double *p=rows+i*cols;
            double *x=out?out+i*cols:tmp;
            double jac=d->apply(p,h,p+end,x,scale);
            if(out)for(int j=end;j<cols;++j)x[j]=p[j];
            if(jac<=INVALID){L[i]=INVALID;continue;}
#ifdef BD_ABSOLUTE_MASS
            // A B companion here uses a log mass prior in MJ. The angular
            // proposal used the frozen chart mass as a scale. Holding each
            // physical wide state fixed, d(log q)/d(log m) = 1.
            int k=d->d->known?13:7;
            if(!(x[k]>3. && x[k]<125.)){L[i]=INVALID;continue;}
            for(int j=0;h[j];++j)if(h[j]=='B'){
                x[d->w+7*j+1]+=std::log(d->x0[k]/x[k]);
            }
#endif
            double l=d->d->eval(x,h,p+end,nullptr);
            L[i]=(l<=INVALID?INVALID:l+jac);
        }
    }
}
