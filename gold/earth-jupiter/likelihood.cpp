// Multi-Keplerian likelihood with linear nuisance terms projected out.
#include <cmath>
#include <vector>
extern "C" void eval(int n,int m,int d,int nb,int np,double* X,double* Q,double* obs,double* pars,double* output){
 const double tau=6.283185307179586;
 std::vector<double> a(n);
 for(int j=0;j<nb;j++){
  double* y=output+j*n;
  for(int k=0;k<n;k++)y[k]=obs[k];
  for(int b=0;b<np;b++){
    double *p=pars+7*(j*np+b);
    double f=tau/exp(p[0]),e=p[1]*p[1]+p[2]*p[2],w=atan2(p[2],p[1]),cw=cos(w),sw=sin(w);
    double K=exp(p[4]),ci=p[5],cp=cos(p[6]),sp=sin(p[6]),sq=sqrt(1-e*e);
    double alpha=K*sq/f/4740.47046/sqrt(1-ci*ci);
    for(int k=0;k<n;k++){
      double* r=X+k*4;
      double M=f*r[0]+p[3]-w;
      double E=M+copysign(.85*e,sin(M));
      for(int l=0;l<9;l++){
        double de=(E-e*sin(E)-M)/(1.-e*cos(E)); E-=de;
        if(fabs(de)<1e-11)break;
      }
      double ce=cos(E),x=ce-e,z=sq*sin(E),u=x*cw-z*sw,v=x*sw+z*cw;
      if(k<m)y[k]-=alpha*((cp*u-sp*v*ci)*r[1]+(sp*u+cp*v*ci)*r[2]);
      else y[k]-=K*(u/(1-e*ce)+e*cw)*r[3];
    }
  }
  for(int i=0;i<d;i++){
    double* q=Q+i*n;double s=0;
    for(int k=0;k<n;k++)s+=q[k]*y[k];
    for(int k=0;k<n;k++)y[k]-=q[k]*s;
  }
 }
}
