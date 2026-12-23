// Batch likelihood. Compile with g++ -std=c++17 -O3 -march=native -fPIC -shared kepler.cc -o kepler.so
#include <cmath>
#include <vector>
#include <algorithm>
constexpr double tau=6.28318530717958647693;
static inline double dot(const double *a,const double *b,int n){
 double r=0;for(int j=0;j<n;j++)r+=a[j]*b[j];return r;
}
struct Orbit{
 double f,e,phi,b,ac,as,bc,bs,kc,ks;
 Orbit(const double *p){
  f=tau/p[0];e=p[1];phi=p[2];b=sqrt(1-e*e);
  double c=p[3],s=sin(p[4]),d=cos(p[4]),u=sin(p[5]),v=cos(p[5]);
  as=p[6]*(v*s+u*c*d);bs=p[6]*(-u*s+v*c*d);
  ac=p[6]*(v*d-u*c*s);bc=p[6]*(-u*d-v*c*s);
  kc=p[7]*v;ks=-p[7]*u;
 }
 inline double calc(const double *a,bool rv){
  double m=f*a[0]+phi;m-=tau*nearbyint(m/tau);
  double E=m+copysign(.85*e,m),s,c;
  for(int j=0;j<8;j++){
   sincos(E,&s,&c);double r=E-e*s-m,d=1-e*c,z=r/(d-.5*r*e*s/d);
   E-=z;if(std::abs(z)<1e-10)break;
  }
  sincos(E,&s,&c);
  if(rv)return a[3]*(kc*(c-e+e*(1-e*c))+ks*b*s)/(1-e*c);
  return (as*a[1]+ac*a[2])*(c-e)+(bs*a[1]+bc*a[2])*s*b;
 }
};
// Flat common astrometric and velocity coefficients. Project out parallax last:
// the orbit in au changes the parallax column, so its determinant must be kept.
extern "C" void eval(int n,int nb,int na,int nq,int nr,int nz,double px,const double* al,
 const double* Q,const double* p0,const double* y,const double* vel,const double* Z,
 const double* rv,const double* par,double* out){
 std::vector<double> col(na),r(nr);
 double den=dot(p0,p0,na);
 for(int k=0;k<n;k++,out+=6){
  std::fill(col.begin(),col.end(),0.);
  std::copy(rv,rv+nr,r.begin());
  for(int t=0;t<nb;t++,par+=8){
   Orbit o(par);
   for(int j=0;j<na-4;j++)col[j]+=o.calc(al+j*4,false);
   for(int j=0;j<nr;j++)r[j]-=o.calc(vel+j*4,true);
  }
  for(int a=0;a<nq;a++){
   const double *q=Q+na*a;
   double h=dot(q,col.data(),na);
   for(int j=0;j<na;j++)col[j]-=h*q[j];
  }
  double c=0,d=0,h=0;
  for(int j=0;j<na;j++){
   double u=y[j]-px*col[j],v=p0[j]+col[j];
   c+=u*u;h+=u*v;d+=v*v;
  }
  c=std::max(0.,c-h*h/d);
  double v=dot(r.data(),r.data(),nr);
  for(int z=0;z<nz;z++){double l=dot(r.data(),Z+z*nr,nr);v-=l*l;}
  v=std::max(v,0.);
  // Inverse-gamma(12.5,12.5) scale mixture, one variance each for astrometry and RV.
  out[0]=-.5*(na-nq-1+25)*log1p(c/25)-.5*log(d/den);
  out[1]=-.5*(nr-nz+25)*log1p(v/25);
  out[2]=px+h/d;out[3]=c;out[4]=v;out[5]=sqrt((25+c)/((25+na-nq-1)*d));
 }
}
