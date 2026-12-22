// Profile 9 linear parameters at every eccentric-longitude optimization step.
// Column order: sin, cos, pf, t*sin, t*cos, cos*cosF, cos*sinF, sin*cosF,
//               sin*sinF, cycles per baseline, h=e*cos(l), k=e*sin(l).
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
#include <array>
using std::abs; using std::sqrt;
using std::max; using std::min;
namespace {
constexpr double pi=3.14159265358979323846;
constexpr double twopi=2*pi;
constexpr double inf=std::numeric_limits<double>::infinity();
struct Datum{double s,c,p,u,y;}; // weighted sin, cos, pf, time scaled to 1, data
struct State{
  double r,h,k;
  double L[12][12],b[12],beta[12];
  double chi,peak;
  int idx;
};
// Lower triangular factorization, supports partially factorized prefixes.
inline bool chol(double L[12][12],int first,int n) {
  for(int i=first;i<n;i++){
    for(int j=0;j<=i;j++){
      double v=L[i][j];
      for(int k=0;k<j;k++)v-=L[i][k]*L[j][k];
      if(i==j){if(!(v>1e-22))return false; L[i][i]=sqrt(v);}
      else L[i][j]=v/L[j][j];
    }
  }
  return true;
}
inline void solve(const double L[12][12],const double *b,double *x,int n){
  for(int i=0;i<n;i++){double s=b[i];for(int j=0;j<i;j++)s-=L[i][j]*x[j];x[i]=s/L[i][i];}
  for(int i=n-1;i>=0;i--){double s=x[i];for(int j=i+1;j<n;j++)s-=L[j][i]*x[j];x[i]=s/L[i][i];}
}
// Solve F - h sinF + k cosF = lambda. The root is within lambda+-e.
inline void ecc(double lambda,double h,double k,double& sn,double& cs,double& inv){
  double a=lambda,lo=lambda-1.,hi=lambda+1.;
  for(int j=0;j<14;j++){
    sn=std::sin(a);cs=std::cos(a);
    const double z=h*sn-k*cs,f=a-lambda-z,d=1-h*cs-k*sn;
    inv=1/d;
    if(abs(f)<2.e-13)return;
    if(f>0)hi=a; else lo=a;
    double t=a-f*d/(d*d-0.5*f*z);
    a=t>lo&&t<hi?t:0.5*(lo+hi);
  }
  for(int j=0;j<32;j++){
    sn=std::sin(a);cs=std::cos(a);
    double f=a-lambda-h*sn+k*cs;
    inv=1/(1-h*cs-k*sn);
    if(abs(f)<1e-11)return;
    if(f>0)hi=a; else lo=a;
    a=0.5*(lo+hi);
  }
}
struct Row{double x[9],sn,cs,inv;};
struct Work{
  int n;double span;
  std::vector<Datum> d;
  std::vector<Row> rows;
  Work(int n0,double days):n(n0),span(days),d(n),rows(n){}
  bool evaluate(State &S,int skip){
    double (*L)[12]=S.L;
    for(int j=0;j<12;j++){std::fill_n(L[j],12,0.);S.b[j]=0;}
    for(int i=0;i<n;i++)if(i!=skip){
      const auto &o=d[i];auto &a=rows[i];
      ecc(twopi*o.u*S.r,S.h,S.k,a.sn,a.cs,a.inv);
      auto x=a.x;
      x[0]=o.s;x[1]=o.c;x[2]=o.p;x[3]=o.u*o.s;x[4]=o.u*o.c;
      x[5]=o.c*a.cs;x[6]=o.c*a.sn;x[7]=o.s*a.cs;x[8]=o.s*a.sn;
      for(int j=0;j<9;j++){
        S.b[j]+=x[j]*o.y;
        for(int m=0;m<=j;m++)L[j][m]+=x[j]*x[m];
      }
    }
    if(!chol(L,0,9))return false;
    auto b=S.beta;
    solve(L,S.b,b,9);S.chi=0;S.idx=-1;S.peak=0;
    std::fill_n(S.b,12,0.);
    for(int i=0;i<n;i++)if(i!=skip){
      const auto &o=d[i];auto &a=rows[i];auto x=a.x;
      double z=o.y;
      for(int j=0;j<9;j++)z-=x[j]*b[j];
      S.chi+=z*z;
      if(abs(z)>S.peak){S.peak=abs(z);S.idx=i;}
      const double deriv=((b[6]*o.c+b[8]*o.s)*a.cs-(b[5]*o.c+b[7]*o.s)*a.sn)*a.inv;
      double J[3]={twopi*o.u*deriv,a.sn*deriv,-a.cs*deriv};
      for(int j=0;j<3;j++){
        S.b[9+j]+=z*J[j];
        for(int m=0;m<9;m++)L[9+j][m]+=J[j]*x[m];
        for(int m=0;m<=j;m++)L[9+j][9+m]+=J[j]*J[m];
      }
    }
    return std::isfinite(S.chi);
  }
  void improve(State &S,int skip,int limit){
    double damp=1.e-3;
    for(int iter=0;iter<limit;iter++){
      double L[12][12],delta[12];
      std::copy_n(&S.L[0][0],144,&L[0][0]);
      for(int j=9;j<12;j++)L[j][j]*=1+damp;
      if(!chol(L,9,12))break;
      solve(L,S.b,delta,12);
      double dr=delta[9],dh=delta[10],dk=delta[11];
      double f=max(1.,max(abs(dr)/.25,std::hypot(dh,dk)/.42));
      State Z{};
      Z.r=std::clamp(S.r+dr/f,span/10000.,span/10.);
      Z.h=S.h+dh/f;Z.k=S.k+dk/f;
      double e=std::hypot(Z.h,Z.k);
      if(e>.99){Z.h*=.99/e;Z.k*=.99/e;}
      if(max(abs(Z.r-S.r),max(abs(Z.h-S.h),abs(Z.k-S.k)))<1e-6)break;
      if(evaluate(Z,skip)&&Z.chi<S.chi){
        double gain=S.chi-Z.chi;
        S=Z;
        if(gain<1e-6*(1+S.chi))break;
        damp=max(1.e-7,damp*.20);
      }else{
        damp*=8.;
        if(damp>1e3)break;
      }
    }
  }
};
// Right multiplication by the symmetric deprojection of the orbital ellipse.
// Singular values give a0 and signed a0*cos(i), independent of sky rotation.
inline void physical(double *b,double &a0,double &inc){
  const double h=b[10],k=b[11],s=sqrt(max(1.e-12,1-h*h-k*k));
  const double t=1/(s*(1+s)),p=1+t*k*k,q=-t*h*k,r=1+t*h*h;
  const double A=b[5]*p+b[6]*q,F=b[5]*q+b[6]*r;
  const double B=b[7]*p+b[8]*q,G=b[7]*q+b[8]*r;
  const double plus=std::hypot(A+G,B-F),minus=std::hypot(A-G,B+F);
  a0=.5*(plus+minus);
  inc=2*std::atan2(sqrt(minus),sqrt(plus));
}
double sigma(const State &S,const double *g){
  double s=0,z[12];
  for(int i=0;i<12;i++){
    double q=g[i];for(int j=0;j<i;j++)q-=S.L[i][j]*z[j];
    z[i]=q/S.L[i][i];s+=z[i]*z[i];
  }
  return sqrt(s);
}
void fit(Work &W,const double* Y,const double *err,double P,double *o,bool clip){
  std::fill_n(o,12,inf);o[9]=-1;
  if(!(P>0&&std::isfinite(P)))return;
  for(int i=0;i<W.n;i++)W.d[i].y=Y[i]/err[i];
  State S{};S.r=W.span/std::clamp(P,10.,10000.);
  if(!W.evaluate(S,-1))return;
  W.improve(S,-1,13);
  if(clip&&S.peak>4&&W.n>15){
    State Z=S;
    if(W.evaluate(Z,S.idx)){o[9]=S.idx;W.improve(Z,S.idx,8);S=Z;}
  }
  double *b=S.beta;b[9]=S.r;b[10]=S.h;b[11]=S.k;
  o[0]=W.span/S.r;o[1]=b[2];o[3]=std::hypot(S.h,S.k);o[8]=S.chi;
  physical(b,o[5],o[11]);
  if(!chol(S.L,9,12))return;
  double g[12]={};g[2]=1;o[2]=sigma(S,g);
  g[2]=0;g[9]=o[0]/S.r;o[10]=sigma(S,g);
  g[9]=0;
  if(o[3]>1e-10){g[10]=S.h/o[3];g[11]=S.k/o[3];o[4]=sigma(S,g);}
  double gi[12]={};
  for(int k:{5,6,7,8,10,11}){
    double d=1e-6*(k<9?max(o[5],1e-7):1.);
    double b0=b[k],u,v,U,V;
    b[k]=b0+d;physical(b,u,v);b[k]=b0-d;physical(b,U,V);b[k]=b0;
    g[k]=(u-U)/(2*d);gi[k]=(v-V)/(2*d);
  }
  o[6]=sigma(S,g);o[7]=sigma(S,gi);
}
}
extern "C" void kepler_batch(int N,int n,const double *t,const double *psi,const double *pf,const double *Y,const double *err,const double *P,double *out,int clip){
  const double dt=t[n-1]-t[0],mid=t[0]+0.5*dt;
  Work W(n,dt*365.25);
  for(int i=0;i<n;i++){
    W.d[i]={std::sin(psi[i])/err[i],std::cos(psi[i])/err[i],pf[i]/err[i],(t[i]-mid)/dt,0.};
  }
  for(int j=0;j<N;j++)fit(W,Y+j*n,err,P[j],out+12*j,clip!=0);
}
