// Joint fit of a known photocentre orbit on A and a trial signal on either side.
// Barycentre positions, motions, colours, Thiele-Innes constants and distance
// are fitted anew even when the only change is to a satellite on B.
#include <cmath>
#include <array>
#include <algorithm>
#include <limits>
namespace {
constexpr double tau=6.2831853071795864769, yr=365.25, AU=149597870.7/86400., MJ=1047.35;
inline double logadd(double a,double b){
    if(a<b)std::swap(a,b);
    return a+std::log1p(std::exp(b-a));
}
inline double sq(double a){return a*a;}
inline void kepler(double mean,double e,double &x,double &y) {
    double l=std::remainder(mean,tau);
    double E=l+std::copysign(.85*e,l);
    for(int i=0;i<15;i++){
        double d=(E-e*std::sin(E)-l)/(1-e*std::cos(E));
        E-=d;if(std::abs(d)<2e-13)break;
    }
    x=std::cos(E);y=std::sin(E);
}
struct Orbit{
    double P,e,f,c,s,n,w,m,mu,a,aG,aK,K,cn,sn,cw,sw,b;
    Orbit(const double *p,double M,double rG=0.,double rK=0.) {
        P=p[0];K=aG=aK=a=m=0.;
        if(P==0.)return;
        e=p[1];f=p[2];c=p[3];s=std::sqrt(1.-c*c);n=p[4];w=p[5];
        double q=p[6];mu=q/(1+q);
        m=q*M*MJ;
        double ar=std::cbrt(M*(1.+q)*sq(P/yr));
        a=mu*ar;
        aG=(rG>0.)?ar*(mu-1./(1.+std::pow(q,-rG))):a;
        aK=(rK>0.)?ar*(mu-1./(1.+std::pow(q,-rK))):a;
        cn=std::cos(n);sn=std::sin(n);cw=std::cos(w);sw=std::sin(w);
        b=std::sqrt(1-e*e);K=tau/P*AU*a*s/b;
    }
    inline double along(double t,double u,double v,bool ir=false)const{
        if(P==0.)return 0.;
        double x,y;kepler(f+tau*t/P,e,x,y);
        double a1=(x-e)*cw-b*y*sw,a2=c*((x-e)*sw+b*y*cw);
        return (ir?aK:aG)*(u*(cn*a1-sn*a2)+v*(sn*a1+cn*a2));
    }
    inline double vel(double t)const{
        if(P==0.)return 0.;
        double x,y;kepler(f+tau*t/P,e,x,y);
        return K*b*(-y*sw+b*x*cw)/(1.-e*x);
    }
};
// Ordering on the sky is [B,G,A,F] in standard Thiele-Innes notation.
// Choose either root of the line-of-sight pair and marginalize its sign.
void line(const double *b,double& major,double& inc,double& C,double& H){
    double u=sq(b[0])+sq(b[2]),v=sq(b[1])+sq(b[3]),z=b[0]*b[1]+b[2]*b[3];
    double aa=.5*(u+v+std::hypot(u-v,2*z));
    major=std::sqrt(aa);inc=(b[2]*b[1]-b[0]*b[3])/aa;
    if (v<u){H=-std::sqrt(std::max(0.,aa-v));C=(H!=0.)?-z/H:0.;}
    else{C=std::sqrt(std::max(0.,aa-u));H=(C!=0.)?-z/C:0.;}
}
constexpr int D=15,MAX=512;
using Row=std::array<double,D+1>;
}
#ifdef PAIRED_GAIA
#include "paired.h"
#endif
extern "C" double mul_ell(const double *data,const double *p,double *out){
    // p0,p1 are the two jitters, p2:5 are P,T,e for the known primary.
    double nrm=data[0],P=p[2],T=p[3],e=p[4],b0=std::sqrt(1-e*e);
    int units=int(data[1]),nr=int(data[2]),quad=int(data[3]);
    data+=4;
    Orbit A(p+16,p[5]),B(p+24,p[6],p[13],p[14]);
    double f=std::pow(1-sq(p[7]),1.5);
    double acc[3]={f*(p[6]+B.m/MJ),-f*(p[5]+A.m/MJ),-f*(p[5]+p[6]+(A.m+B.m)/MJ)};
    Row normal[D+1]={};int N=0;
    int first=0;
    if(quad>=10){
#ifdef PAIRED_GAIA
        if(!gaia_joint(data,p,A,B,acc,nrm,N,normal))return -1.e186;
        first=2;quad-=10;
#else
        return -1.e187;
#endif
    }
    for(int k=first;k<units;k++){
        int n=int(*data++);
        if(n>MAX||n<=0)return -1.e200;
        N+=n;
        const double *lam=data;data+=n;
        const double *fixed=data;data+=n*8;
        const double *Z=data;data+=n*n;
        const double *co=data;data+=n*3;
        std::array<double,5> var[MAX]={};
        for(int i=0;i<n;i++){
            double t=co[3*i],u=co[3*i+1],v=co[3*i+2];
            if(k!=1){
                double x,y;kepler(tau*(t-T)/P,e,x,y);
                double r=(k==2)?-p[8]:1.;
                var[i][0]=r*u*(x-e);var[i][1]=r*u*b0*y;
                var[i][2]=r*v*(x-e);var[i][3]=r*v*b0*y;
            }
            var[i][4]=(k==0)?A.along(t,u,v):(k==1)?B.along(t,u,v):
                  B.along(t,u,v,true)-A.along(t,u,v,true);
        }
        double j2=k<2?sq(p[k]):0.;
        Row row={};
        for(int i=0;i<n;i++){
            const double *r=fixed+8*i;
            double scale=1.+j2*lam[i],iv=1./scale;nrm+=std::log(scale);
            const double *v=Z+i*n;
            row[15]=r[0]-acc[k]*r[1];
            row[14]=r[2];
            row[10]=row[11]=row[12]=row[13]=0.;
            if(k!=1) {
                for(int l=0;l<n;l++){
                    double w=v[l];
                    for(int m=0;m<5;m++)row[10+m]+=w*var[l][m];
                }
            } else if(B.P!=0.){
                for(int l=0;l<n;l++)row[14]+=v[l]*var[l][4];
            }
            for(int j=0;j<5;j++){
                row[j]=(k==0)?r[j+3]:(k==2)?-r[j+3]:0.;
                row[j+5]=(k==1||k==2)?r[j+3]:0.;
            }
            int begin=k==1?5:0;
            for(int j=begin;j<=D;j++){
                double w=iv*row[j];if(w==0.)continue;
                for(int m=j;m<=D;m++)normal[j][m]+=w*row[m];
            }
        }
    }
    // Upper Cholesky, retaining the fixed-measure volume of every nuisance.
    for(int i=0;i<D;i++){
        double v=normal[i][i];
        if(!(v>0.))return -1.e190;
        nrm+=std::log(v);
        double d=std::sqrt(v);normal[i][i]=d;
        for(int j=i+1;j<=D;j++)normal[i][j]/=d;
        for(int j=i+1;j<=D;j++)
            for(int m=j;m<=D;m++)normal[j][m]-=normal[i][j]*normal[i][m];
    }
    double chi=normal[D][D],beta[D]={},R[5][5]={};
    for(int i=D-1;i>=0;i--){
        double y=normal[i][D];
        for(int j=i+1;j<D;j++)y-=normal[i][j]*beta[j];
        beta[i]=y/normal[i][i];
        if(i<10)continue;
        for(int m=i;m<D;m++){
            double g=i==m?1.:0.;
            for(int j=i+1;j<=m;j++)g-=normal[i][j]*R[j-10][m-10];
            R[i-10][m-10]=g/normal[i][i];
        }
    }
    double par=beta[14];
    if(par<=0.||!(chi>=-.0002))return -1.e180;
    double major,inc,C,H;line(beta+10,major,inc,C,H);
    double ks=tau*AU/P*std::hypot(C,H)/par/b0;
    double sky=-.5*(chi+nrm+(N-D)*std::log(tau));
    double vel=0.,prob=.5;
    if(nr>0){
        // Sufficient statistics for velocity likelihood quadratic in C/pi,H/pi.
        // The RV channels have independent additive constants and two jitters.
        double G[3][3]={},vr=0.;
        for(int l=0;l<nr;l++){
            int n=int(*data++);double sum[3]={},W=0.;
            double q=sq(p[l==2?11:10]);
            vr+=(n-1)*std::log(tau);
            for(int i=0;i<n;i++){
                double t=data[0],x,y;kepler(tau*(t-T)/P,e,x,y);
                double m=tau*AU/P/(1-e*x);
                double r[]={data[1]-A.vel(t),-m*y,m*b0*x};
                double d=data[2]+q,w=1./d;W+=w;vr+=std::log(d);data+=3;
                for(int j=0;j<3;j++){
                    sum[j]+=w*r[j];
                    for(int k=0;k<3;k++)G[j][k]+=w*r[j]*r[k];
                }
            }
            vr+=std::log(W);
            for(int j=0;j<3;j++)
                for(int k=0;k<3;k++)G[j][k]-=sum[j]*sum[k]/W;
        }
        // RV residuals can lie far from the photocentre-only posterior,
        // especially when the trial activity jitter is very small. Centre
        // the quadrature separately for each node. Always include the
        // ratio of the original to the proposal Gaussian density.
        auto response=[&](double *z, double *v){
            double x[5],a,c,cc,hh;
            for(int j=0;j<5;j++){
                x[j]=beta[j+10];
                for(int k=j;k<5;k++)x[j]+=R[j][k]*z[k];
            }
            line(x,a,c,cc,hh);
            if(cc*C+hh*H<0.){cc=-cc;hh=-hh;}
            v[0]=p[9]*cc/x[4];v[1]=p[9]*hh/x[4];
        };
        auto integrate=[&](double sign){
            double z[5]={},U[5][5]={},ld=0.;
            for(int it=0;it<(quad?2:0);it++){
                double J[5][2],v[2];
                response(z,v);
                for(int j=0;j<5;j++){
                    double d[2],e[2];const double step=.002;
                    z[j]+=step;response(z,d);
                    z[j]-=2*step;response(z,e);z[j]+=step;
                    for(int l=0;l<2;l++){
                        J[j][l]=(d[l]-e[l])/(2*step);v[l]-=J[j][l]*z[j];
                    }
                }
                double y[5]={};ld=0.;
                for(int i=0;i<5;i++){
                    double u=G[1][1]*J[i][0]+G[1][2]*J[i][1];
                    double w=G[1][2]*J[i][0]+G[2][2]*J[i][1];
                    y[i]=sign*(J[i][0]*G[0][1]+J[i][1]*G[0][2])-u*v[0]-w*v[1];
                    for(int j=i;j<5;j++){
                        double d=(i==j)+u*J[j][0]+w*J[j][1];
                        for(int l=0;l<i;l++)d-=U[l][i]*U[l][j];
                        U[i][j]=(i==j)?std::sqrt(d):d/U[i][i];
                    }
                    ld+=std::log(U[i][i]);
                    for(int l=0;l<i;l++)y[i]-=U[l][i]*y[l];
                    y[i]/=U[i][i];
                }
                for(int i=4;i>=0;i--){
                    z[i]=y[i];
                    for(int j=i+1;j<5;j++)z[i]-=U[i][j]*z[j];
                    z[i]/=U[i][i];
                }
            }
            // Positive degree-five rule in five dimensions.
            double sum=-1.e200;
            for(int i=0;i<(quad?43:1);i++){
                double r[5]={},w=quad?2./7.:1.;
                if(i>0&&i<=10){
                    r[(i-1)/2]=((i%2)?1.:-1.)*std::sqrt(7.);
                    w=1./49.;
                } else if(i>10){
                    for(int j=0;j<5;j++)r[j]=((i-11)&(1<<j)?1.:-1.)*std::sqrt(7./5.);
                    w=25./(49.*32.);
                }
                double val[5]={},factor=0.;
                if(quad)for(int j=4;j>=0;j--){
                    val[j]=r[j];
                    for(int k=j+1;k<5;k++)val[j]-=U[j][k]*val[k];
                    val[j]/=U[j][j];
                }
                for(int j=0;j<5;j++){
                    val[j]+=z[j];factor+=.5*(sq(r[j])-sq(val[j]));
                }
                double h[2];response(val,h);
                double u=h[0],v=h[1];
                double form=G[0][0]+sq(u)*G[1][1]+sq(v)*G[2][2]+2*u*v*G[1][2]+vr;
                double t=std::log(w)+factor-.5*form+sign*(u*G[0][1]+v*G[0][2]);
                sum=logadd(sum,t);
            }
            return sum-ld;
        };
        double near=integrate(1.),far=integrate(-1.);
        vel=logadd(near,far)-std::log(2.);
        prob=std::exp(near-logadd(near,far));
    }
    double values[]={chi,par,R[4][4],major,inc,ks,vel,prob,A.m,B.m,A.a*par,B.a*par,A.K,B.K,
                    B.aG*par,B.aK*par,ks*p[9],C,H,sky};
    std::copy(values,values+20,out);
    std::copy(beta,beta+D,out+20);
    for(int i=0;i<5;i++)for(int j=0;j<5;j++)out[35+5*i+j]=R[i][j];
    return sky+vel;
}
