// HD 4113 two-Keplerian likelihood. Coordinates are north, east, away from us.
// Years, AU, solar masses internally. Input times are JD, measurements m/s or mas.
#include <cmath>
#include <algorithm>
#include <vector>
using namespace std;
namespace {
#include "rv_noise.hpp"
constexpr double tau=6.283185307179586, GM=39.476926408897626,
    MJ=1047.5655146604772, speed=4740.470463533348;
double epoch=2457589.5;
constexpr int D=11, L=12;
struct V {
    double n,e,z;
    V operator*(double s)const{return {n*s,e*s,z*s};}
    V operator+(V b)const{return {n+b.n,e+b.e,z+b.z};}
    double dot(V b)const{return n*b.n+e*b.e+z*b.z;}
    V cross(V b)const{return {e*b.z-z*b.e,z*b.n-n*b.z,n*b.e-e*b.n};}
    double norm()const{return sqrt(dot(*this));}
};
struct Orbit {
    V X,Y;
    double e,n,M;
    void at(double t, V& pos, double& rv) const{
        double m=M+n*t;
        m-=tau*nearbyint(m/tau);
        double E=m+copysign(.85*e,m),s=0,c=0;
        for(int k=0;k<14;++k){
            s=sin(E); c=cos(E);
            double f=E-e*s-m;
            if(abs(f)<2e-14)break;
            double d=1-e*c;
            E-=f/(d-.5*e*s*f/d);
        }
        pos=X*(c-e)+Y*s;
        rv=n*(-X.z*s+Y.z*c)/(1-e*c)*speed;
    }
};
struct Row {double t,type,value,err,group,x[D];};
vector<Row> rows;
double frame_sd[5];
bool shared;
// Default is the physical model. Other amplitudes serve as predictive controls.
double gaia_b_scale=1.;
// Optional Gaussian calibration terms. Zero length preserves the legacy
// independently whitened imaging rows exactly. The wrapper checks all dimensions.
vector<double> image_invL, image_y, image_model;
double image_logdet=0, colour_precision=0, gaia_fixed=-1;
inline void add(double A[][L], const double *x, double w){
    for(int j=0;j<L;++j){
        double a=w*x[j];
        if(a)for(int k=0;k<=j;++k)A[j][k]+=a*x[k];
    }
}
// In the Student likelihood sample one real coordinate per RV offset.
// z=(gamma-gamma_G)*sqrt(W). The Jacobian d gamma / dz = W^(-1/2)
// gives exactly the same log(W) term as Gaussian offset integration.
struct StudentRV {
    struct Datum {double d, variance; int group;};
    vector<Datum> data;
    const double *z;
    double nu;
    double gamma[12];
    StudentRV(const double *p,int n) : z(p), nu(n) {data.reserve(rows.size());}
    double deviance(int nr) const {
        double s=0;
        for(const auto &r:data) {
            double residual=r.d-gamma[r.group];
            s+=log1p(residual*residual/(nu*r.variance));
        }
        // Same normalization as integrated Gaussian likelihood, with
        // standard normal density in the additional nr dimensions.
        double a=lgamma((nu+1)*.5)-lgamma(nu*.5)-.5*log(nu*.5);
        return (nu+1.)*s-2.*data.size()*a+nr*log(tau);
    }
};
double eval(const double *p, double *out, double ccd_uas=0., int nr=7, bool variable=false,
            RVFilter *gp=nullptr, StudentRV *student=nullptr){
    if(nr<1 || nr>12)return -INFINITY;
    if(!(ccd_uas>=0))return -INFINITY;
    const double ccd_var=ccd_uas*ccd_uas*1.e-6;
    // b: period, periastron relative to JD 2451145, e, omega, K, cos(i), node
    // C: projected radius, PA, depth, sky-radial, sky-tangential, LOS speeds, mass
    double P=p[0],e=p[2],K=p[4],ci=p[5],rho=p[7],mc=p[13]/MJ,star=p[14];
    if(!(P>510 && P<540 && abs(p[1])<P/2 && e>0 && e<.985 && K>10 && K<300
        && abs(ci)<1 && rho>0 && p[13]>5 && p[13]<300 && star>.5 && star<1.6))return -INFINITY;
    // Period and K log-uniform, phase uniform within one cycle. Flat in cos(i).
    double lp=-2*log(P)-log(K)-.5*pow((star-1.05)/.07,2);
    lp-=.5*pow(ccd_uas/100.,2); // optional independent CCD scale (microarcseconds)
    for(int i=15;i<17+nr;++i){
        if(p[i]<0)return -INFINITY;
        double scale=i<15+nr?10:(i==15+nr?2.16:50.);
        lp-=.5*pow(p[i]/scale,2);
    }
    double si=sqrt(1-ci*ci), nb=tau*365.25/P, eb=sqrt(1-e*e), ab=K*eb/(nb*si*speed);
    double f=ab*ab*ab*nb*nb/GM,mb=cbrt(f*star*star);
    for(int k=0;k<7;k++)mb-=(mb*mb*mb/((star+mb)*(star+mb))-f)
        *pow(star+mb,3)/(mb*mb*(3*star+mb));
    double cw=cos(p[3]),sw=sin(p[3]),co=cos(p[6]),so=sin(p[6]);
    V a={co,so,0},b={-so*ci,co*ci,si};
    Orbit inner{(a*cw+b*sw)*ab,(b*cw+a*(-sw))*(ab*eb),e,nb,nb*(epoch-2451145.-p[1])/365.25};
    double ca=cos(p[8]),sa=sin(p[8]);
    V r={rho*ca,rho*sa,p[9]},v={p[10]*ca-p[11]*sa,p[10]*sa+p[11]*ca,p[12]};
    double mt=star+mb+mc,mu=GM*mt,R=r.norm(),inv=2/R-v.dot(v)/mu;
    if(inv<=0)return -INFINITY;
    double ac=1/inv,nc=sqrt(mu*inv*inv*inv),Pc=tau/nc;
    if(Pc<40 || Pc>6000)return -INFINITY;
    V h=r.cross(v),ecc=v.cross(h)*(1/mu)+r*(-1/R);
    double H=h.norm(),ec=ecc.norm();
    if(!(ec>0 && ec<.98 && H>0))return -INFINITY;
    // Delaunay volume for (ln P,e,M,cos i,omega,node) is proportional
    // to (mu*a)^(3/2)*e. Cylindrical sky coordinates contribute rho.
    lp+=log(rho)-log(p[13])-1.5*log(mu*ac)-log(ec);
    double E=atan2(r.dot(v)/sqrt(mu*ac),1-R/ac);
    Orbit outer{ecc*(ac/ec), h.cross(ecc)*(ac*sqrt(1-ec*ec)/(H*ec)),ec,nc,E-ec*sin(E)};
    double q=-mc/mt;
    double A[L][L]={},rvW[12]={},rvY[12]={},rvYY=0,ld=0;
    double sums[L]={},weight=0,gvar=pow(p[16+nr]*.001,2);
    if(gaia_fixed>=0)gvar=gaia_fixed*gaia_fixed;
    int group=-1,im=0;
    auto finish=[&](){
        if(weight>0){
            add(A,sums,-gvar/(1+gvar*weight));
            ld+=log1p(gvar*weight);
            fill(sums,sums+L,0); weight=0;
        }
    };
    for(const Row &row:rows){
        V bi,rel; double vb,vc;
        inner.at(row.t,bi,vb); outer.at(row.t,rel,vc);
        int type=int(row.type),g=int(row.group);
        double var=row.err*row.err;
        if(type==0){
            if(g<0 || g>=nr)return -INFINITY;
            var+=p[15+g]*p[15+g];
            double d=row.value-vb-q*vc;
            if(gp) {
                if(!gp->add(row.t,d,g,var,ld))return -INFINITY;
                continue;
            }
            if(student)student->data.push_back({d,var,g});
            rvW[g]+=1/var; rvY[g]+=d/var; rvYY+=d*d/var;
            ld+=log(var);
            continue;
        }
        bool block=type==1 && shared;
        if(type==1)var+=ccd_var;
        if(type==1 && !shared)var+=gvar;
        if(type==2)var+=p[15+nr]*p[15+nr];
        double x[L];
        copy(row.x,row.x+D,x); x[D]=row.value;
        if(type==3){
            V img=rel+bi*(-1);
            x[4]=img.n*x[1]+img.e*x[0];
            if(!image_model.empty()){
                image_model[im++]=x[4];
                continue;
            }
            x[0]=x[1]=0;
        }else{
            V reflex=(type==1?bi*gaia_b_scale:bi)+rel*q;
            x[4]+=reflex.n*x[1]+reflex.e*x[0];
        }
        double w=1/var;
        if(block){
            if(g!=group){finish();group=g;}
            weight+=w;
            for(int j=0;j<L;++j)sums[j]+=w*x[j];
        }
        ld+=log(var);
        add(A,x,w);
    }
    finish();
    if(im>0){
        // Unlike the sky-plane basis vectors, the time-dependent predicted
        // coordinates can be whitened across different nights after propagation.
        for(int j=0;j<im;++j){
            double b=0;
            for(int k=0;k<=j;++k)b+=image_invL[j*im+k]*image_model[k];
            A[4][4]+=b*b;
            A[D][4]+=b*image_y[j];
            A[D][D]+=image_y[j]*image_y[j];
        }
        ld+=image_logdet;
    }
    A[5][5]+=colour_precision;
    if(gp && !gp->finish(rvYY,ld,out?out+159:nullptr))return -INFINITY;
    for(int j=0;j<nr && !gp;++j){
        if(!(rvW[j]>0))return -INFINITY;
        rvYY-=rvY[j]*rvY[j]/rvW[j];
        ld+=log(rvW[j]);
        if(student)student->gamma[j]=rvY[j]/rvW[j]+student->z[j]/sqrt(rvW[j]);
        if(out){
            const int k=variable?159:10;
            out[k+j]=student?student->gamma[j]:rvY[j]/rvW[j];
            out[k+nr+j]=student?0.:1/sqrt(rvW[j]);
        }
    }
    if(student)rvYY=student->deviance(nr);
    for(int i=0;i<5;i++)A[6+i][6+i]+=1/(frame_sd[i]*frame_sd[i]);
    // Gaussian integration, including the determinant, over all linear terms.
    for(int i=0;i<D;++i){
        if(!(A[i][i]>0))return -INFINITY;
        ld+=log(A[i][i]);
        A[i][i]=sqrt(A[i][i]);
        for(int j=i+1;j<L;++j)A[j][i]/=A[i][i];
        for(int j=i+1;j<L;++j)
            for(int k=i+1;k<=j;++k)A[j][k]-=A[j][i]*A[k][i];
    }
    if(out){
        out[0]=mb*MJ;out[1]=Pc;out[2]=ec;out[3]=h.z/H;
        out[4]=atan2(h.n,-h.e);out[5]=ac;out[6]=rvYY;out[7]=A[D][D];
        out[8]=ld;out[9]=lp;
        for(int j=0;j<D;++j){
            out[24+j]=A[D][j];
            for(int k=0;k<D;++k)out[24+D+j*D+k]=A[j][k];
        }
        double om=atan2(ecc.z/sqrt(1-h.z*h.z/(H*H)),ecc.n*cos(out[4])+ecc.e*sin(out[4]));
        out[156]=om;out[157]=outer.M;out[158]=-q*nc*ac*sqrt(1-out[3]*out[3])*speed/sqrt(1-ec*ec);
    }
    double ans=lp-.5*(rvYY+A[D][D]+ld);
    return isfinite(ans)?ans:-INFINITY;
}
}
extern "C" void init_epoch(int n, const double* data, const double* sd, int use_shared, double jd){
    epoch=jd;
    gaia_b_scale=1.;
    image_invL.clear();image_y.clear();image_model.clear();
    image_logdet=0;colour_precision=0;gaia_fixed=-1;
    rows.resize(n); shared=use_shared;
    for(int i=0;i<n;++i){
        const double *p=data+16*i;
        rows[i]={(p[0]-epoch)/365.25,p[1],p[2],p[3],p[4],{}};
        copy(p+5,p+16,rows[i].x);
    }
    copy(sd,sd+5,frame_sd);
}
extern "C" void set_gaia_b(double scale){gaia_b_scale=scale;}
extern "C" int init_calibration(int n,const double *invL,const double *y,double logdet,double cprec,double fixed){
    int m=0;
    for(const Row &r:rows)if(int(r.type)==3)++m;
    if(n<0 || (n!=0 && n!=m))return 1;
    if(n>0){
        image_invL.assign(invL,invL+n*n);
        image_y.assign(y,y+n);
        image_model.resize(n);
    }
    image_logdet=logdet;
    colour_precision=cprec;
    gaia_fixed=fixed;
    return 0;
}
extern "C" void batch(int n,const double *p,double *values,double *extra){
    for(int i=0;i<n;++i)values[i]=eval(p+24*i,extra?extra+159*i:nullptr);
}
extern "C" void batch25(int n,const double *p,double *values,double *extra){
    for(int i=0;i<n;++i)values[i]=eval(p+25*i,extra?extra+159*i:nullptr,p[25*i+24]);
}
extern "C" void batch_rv(int n,int nr,const double *p,double *values,double *extra){
    const int d=18+nr, stride=159+2*nr;
    for(int i=0;i<n;++i)values[i]=eval(p+d*i,extra?extra+stride*i:nullptr,
                                      p[d*i+d-1],nr,true);
}
extern "C" void batch_gp(int n,int nr,const double *p,double *values,double *extra){
    // As in batch_rv, with two additional parameters after the CCD scale.
    // Half-N(5 m/s) amplitude, log-uniform timescale in 1--365.25 days.
    const int d=20+nr, stride=159+nr+nr*nr;
    for(int i=0;i<n;++i) {
        const double *z=p+d*i;
        const double s=z[d-2],log_days=z[d-1];
        if(!(s>=0. && log_days>=0. && log_days<=log(365.25))){
            values[i]=-INFINITY;
            continue;
        }
        RVFilter filter(nr,s,exp(log_days));
        double *info=extra ? extra+stride*i : nullptr;
        values[i]=eval(z,info,z[d-3],nr,true,&filter)-.5*s*s/25.;
        if(info && isfinite(values[i])) info[9]-=.5*s*s/25.;
    }
}
extern "C" void batch_student(int n,int nr,int nu,const double *p,double *values,double *extra){
    const int d=18+2*nr, stride=159+2*nr;
    for(int i=0;i<n;++i) {
        const double *z=p+d*i;
        StudentRV student(z+18+nr,nu);
        values[i]=eval(z,extra?extra+stride*i:nullptr,z[17+nr],nr,true,nullptr,&student);
    }
}
