#include <cmath>
extern "C" double ll(double *p,double *t,double *v,int n,int trend,double *out){
double P=exp(p[0]), e=p[1], w=p[2],phase=p[3],K=exp(p[4]),cw=cos(w),sw=sin(w)*sqrt(1-e*e);
double r=0,rr=0,x=0,xx=0,xr=0;
for (int j=0;j<n;j++){
 double M=remainder(6.283185307179586*(t[j]/P-phase),6.283185307179586);
 double E=M+copysign(.85*e,M);
 for(int l=0;l<12;l++){double d=(E-e*sin(E)-M)/(1-e*cos(E));E-=d;if(fabs(d)<1e-12)break;}
 double f=v[j]-K*(cw*(cos(E)-e)-sw*sin(E))/(1-e*cos(E))-K*e*cw;
 // cos(nu)=(cos E-e)/(1-e cos E)
 double z=t[j]/365.25;
 r+=f;rr+=f*f;x+=z;xx+=z*z;xr+=z*f;
}
double b=trend?(xr-x*r/n)/(xx-x*x/n):0;
double chi=rr-r*r/n-b*(xr-x*r/n);
out[0]=(r-b*x)/n;out[1]=b;out[2]=sqrt(chi/n);
return -.5*(n-1-trend)*log(chi/n);
}
