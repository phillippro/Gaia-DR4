// The exact linear distance dependence permits scalar parallax integration
// after projection of all the other nuisance parameters within each data set.
#include <cmath>
#include <algorithm>
namespace {
constexpr double tau=6.2831853071795864769,kv=149597870.7/86400.;
struct Orbit {
    bool on=false;
    double P=0,e=0,l=0,ci=0,b=0,co=0,so=0,cf=0,sf=0,si=0,a=0,m=0,K=0,aG=0,aK=0;
    Orbit(const double *u,const double *power) {
        if(u[0]<=0) return;
        on=true;
        P=u[0];e=u[1];l=u[2];ci=u[3];si=std::sqrt(1-ci*ci);
        b=std::sqrt(1-e*e);co=std::cos(u[4]);so=std::sin(u[4]);
        cf=std::cos(u[5]);sf=std::sin(u[5]);
        double q=u[7],mu=q/(1+q);
        double s=std::cbrt(u[6]*(1+q)*P*P/(365.25*365.25));
        m=q*u[6]*1047.35;
        a=s*mu;
        K=tau*kv/P*a*si/b;
        aG=aK=a;
        if(power && power[0]>0){
            double g=std::pow(q,power[0]),k=std::pow(q,power[1]);
            aG=s*(mu-g/(1+g)); aK=s*(mu-k/(1+k));
        }
    }
    inline double operator()(double t,double u,double v,bool ir,bool rv) const {
        if(!on)return 0.;
        const double L=std::remainder(l+tau*t/P,tau);
        double E=L+std::copysign(.85*e,L);
        for(int j=0;j<18;++j){
            double d=(E-e*std::sin(E)-L)/(1-e*std::cos(E));E-=d;
            if(std::abs(d)<2.e-13)break;
        }
        double x=std::cos(E),y=std::sin(E);
        if(rv)return a*si*tau*kv/P*(-sf*y+cf*b*x)/(1.-e*x);
        double X=cf*(x-e)-sf*b*y,Y=ci*(sf*(x-e)+cf*b*y);
        return (ir?aK:aG)*(u*(co*X-so*Y)+v*(so*X+co*Y));
    }
};
}
extern "C" double al_eval(const double* data,const double* p,double* out){
    const double pi=data[0];int nb=int(data[1]);data+=2;
    Orbit A(p+3,nullptr),B(p+11,p+19);
    double logz=0.,Q=0.,g=0.,h=0.,qb[3]={},hb[3]={},gb[3]={};
    for(int k=0;k<nb;k++){
        const int n=int(data[0]),w=int(data[1]);logz+=data[2];data+=3;
        if(n>256 || n<1 || w<1 || w>=n)return -1.e100;
        const Orbit&orb=k==1?B:A;
        double f[256];
        if(orb.on)for(int i=0;i<n;i++){
            const double* q=data+i*4;
            f[i]=orb(q[0],q[1],q[2],q[3]>0,k==2);
        }
        data+=4*n;const double *z=data+3*w;
        for(int a=0;a<w;a++,z+=n,data+=3){
            double d=0.;
            if(orb.on)for(int i=0;i<n;i++)d+=z[i]*f[i];
            double r=data[0]-(k==2?d:pi*d);
            double c=k==2?0.:data[1]+d;
            const double v=1.+p[k]*p[k]*data[2];
            logz-=.5*std::log(v);
            qb[k]+=r*r/v;hb[k]+=c*c/v;gb[k]+=c*r/v;
        }
        data+=n*w;Q+=qb[k];g+=gb[k];h+=hb[k];
    }
    double corr=g/h;logz+=.5*(std::log(tau/h)-Q+g*corr);
    out[0]=pi+corr;out[1]=1./std::sqrt(h);out[2]=Q-g*corr;
    for(int k=0;k<3;k++)out[3+k]=qb[k]-2*gb[k]*corr+hb[k]*corr*corr;
    out[6]=A.m;out[7]=B.m;out[8]=A.a*out[0];out[9]=B.a*out[0];out[10]=A.K;out[11]=B.K;
    out[12]=B.aG*out[0];out[13]=B.aK*out[0];
    return logz;
}
