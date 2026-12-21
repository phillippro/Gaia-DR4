#include <cmath>
using namespace std;
inline void orbit(double t,const double*x,double&u,double&v){
 double M=6.283185307179586*t/x[10]+x[13],e=x[12],E=M+e*sin(M);
 for(int j=0;j<5;j++)E-=(E-e*sin(E)-M)/(1-e*cos(E));
 u=cos(E);v=sin(E);
}
extern "C" void calc(int n,int dim,int nr,int na,double*R,double*A,double*X,double*out,int mode){
#pragma omp parallel for num_threads(4)
 for(int i=0;i<n;i++){
 double*x=X+dim*i, K=x[11],e=x[12],f=sqrt(1-e*e),c=cos(x[14]),s=sin(x[14]),ci=x[15],co=cos(x[16]),so=sin(x[16]);
 double ll=0,aa=1./9,ab=0,bb=0;
 for(int k=0;k<nr;){
 int j=R[k*4+3];double g=j==0?x[6]:j==1?x[7]:j==5?x[8]:0;
 double w=0,d=0,h=0,a=0,b=0,r=0,m=0,z=0,p=g*g,last=R[k*4];
 for(;k<nr && R[k*4+3]==j;k++){
 double t=R[k*4],y=R[k*4+1],er=R[k*4+2],u,v;
 if(K){orbit(t,x,u,v);y-=K*((1-e*e)*u*c-f*v*s)/(1-e*u);}
 double rho=exp(-(t-last)/x[9]);last=t;p=p*rho*rho+g*g*(1-rho*rho);
 double V=p+er*er+x[j]*x[j],l=1/V;
 double Y=y-rho*m,T=t/365.25-rho*z,B=1-rho*r;
 m=m*rho+p*l*Y;z=z*rho+p*l*T;r=r*rho+p*l*B;p*=1-p*l;
 ll-=.5*log(V);w+=B*B*l;d+=Y*B*l;h+=T*B*l;a+=T*T*l;b+=T*Y*l;bb+=Y*Y*l;
 }
 ll-=.5*log(w);aa+=a-h*h/w;ab+=b-d*h/w;bb-=d*d/w;
 }
 ll-=.5*(bb-ab*ab/aa+log(aa*9));out[2*i]=ll;
 double l=0,q[5]={};
 if(K&&mode){
 double alpha=K*x[10]*.0048155*f/sqrt(1-ci*ci);
 for(int k=0;k<na;k++){
 double*a=A+10*k,u,v; orbit(a[0],x,u,v);u-=e;v*=f;
 double o=alpha*((u*c-v*s)*(a[1]*co+a[2]*so)+(u*s+v*c)*ci*(a[2]*co-a[1]*so))/a[3];
 l+=o*(a[4]-.5*o);for(int j=0;j<5;j++)q[j]+=a[5+j]*o;
 }
 for(double v:q)l+=.5*v*v;
 }
 out[2*i+1]=l;
 }}
