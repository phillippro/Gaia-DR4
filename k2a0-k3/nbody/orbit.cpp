#include <cmath>
#include <algorithm>
#include "coef.h"
using namespace std;
const double G=0.0002959122082855911, tau=2*M_PI;
struct V{double x,y,z;
 V operator+(V b)const{return {x+b.x,y+b.y,z+b.z};}
 V operator-(V b)const{return {x-b.x,y-b.y,z-b.z};}
 V operator*(double b)const{return {x*b,y*b,z*b};}
 double sq()const{return x*x+y*y+z*z;}
};
struct State{V r[4],v[4];};
void join(State &s,const double *p,const double *m,int left,int right,double t){
 double ml=0,mr=0;
 for(int j=0;j<4;j++){if(left>>j&1)ml+=m[j];if(right>>j&1)mr+=m[j];}
 double P=p[0],e=p[1],M=tau*(t-p[2])/P,i=p[3],w=p[4],O=p[5]-w, a=cbrt(G*(ml+mr)*P*P/(tau*tau));
 double E=M+.85*e*copysign(1.,sin(M));for(int j=0;j<10;j++)E-=(E-e*sin(E)-M)/(1-e*cos(E));
 V l={cos(O),sin(O),0},h={-sin(O)*cos(i),cos(O)*cos(i),sin(i)};
 V u=l*cos(w)+h*sin(w),b=(h*cos(w)-l*sin(w))*sqrt(1-e*e);
 V r=(u*(cos(E)-e)+b*sin(E))*a,v=(b*cos(E)-u*sin(E))*(a*tau/P/(1-e*cos(E)));
 for(int j=0;j<4;j++){
 double f=((left>>j&1)?mr:((right>>j&1)?-ml:0))/(ml+mr);
 s.r[j]=s.r[j]+r*f;s.v[j]=s.v[j]+v*f;}
}
State initial(int mode,const double *p,const double *m,double t){
 State s={};join(s,p+11,m,1,2,t);
 if(mode==22) join(s,p+22,m,4,8,t);
 if(mode==31) join(s,p+22,m,3,8,t);
 join(s,p+5,m,mode==31?11:3,mode==22?12:4,t);return s;
}
template<int N> inline bool rhs(const State &s,const double *m,State &k){
 for(int i=0;i<N;i++){k.r[i]=s.v[i];k.v[i]={};}
 for(int i=0;i<N;i++)for(int j=0;j<i;j++){
 V d=s.r[i]-s.r[j];double r=d.sq();if(r<.000025||r>400)return false;
 V a=d*(G/(r*sqrt(r)));k.v[i]=k.v[i]-a*m[j];k.v[j]=k.v[j]+a*m[i];}
 return true;
}
template<int N> inline void add(State &s,const State &k,double a){
 for(int j=0;j<N;j++){s.r[j]=s.r[j]+k.r[j]*a;s.v[j]=s.v[j]+k.v[j]*a;}}
template<int N> bool step(State &s,const double *m,double dt){
 State K[12];if(!rhs<N>(s,m,K[0]))return false;
 for(int j=1;j<12;j++){State z=s;
 for(int l=0;l<j;l++)if(A[j][l]!=0)add<N>(z,K[l],dt*A[j][l]);
 if(!rhs<N>(z,m,K[j]))return false;}
 for(int l=0;l<12;l++)if(B[l]!=0)add<N>(s,K[l],dt*B[l]);return true;
}
template<int N> int solve(int mode,const double *p,const double *t,int n,double *out,double maxstep,int kepler){
 double m[4]={p[0],p[1],p[2],N==4?p[20]:0},f[4]={1,p[3],p[4],N==4?p[21]:0};
 int mid=lower_bound(t,t+n,0.)-t;
 for(int sign:{1,-1}){
 State s=initial(mode,p,m,0);double now=0;
 for(int j=sign==1?mid:mid-1;j>=0&&j<n;j+=sign){
 if(kepler)s=initial(mode,p,m,t[j]);else{
 while(fabs(t[j]-now)>1e-10){
 double h=min(maxstep,abs(t[j]-now));
 for(int l=0;l<N;l++)for(int k=0;k<l;k++){
 double r=(s.r[l]-s.r[k]).sq();double h2=.050625*r*sqrt(r)/(G*(m[l]+m[k]));
 if(h*h>h2)h=sqrt(h2);}
 if(h<1.e-8||!step<N>(s,m,sign*h))return 0;now+=sign*h;}
 }
 V pos={};double flux=0;
 for(int k=0;k<N;k++){pos=pos+s.r[k]*f[k];flux+=f[k];out[6*j+2+k]=s.v[k].z*1731.4568368;}
 out[6*j]=pos.x/flux;out[6*j+1]=pos.y/flux;
 }}
 return 1;
}
extern "C" int predict(int mode,const double*p,const double*t,int n,double*out,double h,int kep){
 return mode==3?solve<3>(mode,p,t,n,out,h,kep):solve<4>(mode,p,t,n,out,h,kep);
}
extern "C" void cart(int mode,const double *p,double *o){
 double m[]={p[0],p[1],p[2],mode==3?0:p[20]};
 State s=initial(mode,p,m,0);
 for(int j=0;j<(mode==3?3:4);j++){V a=s.r[j],b=s.v[j];o[7*j]=m[j];o[7*j+1]=a.x;o[7*j+2]=a.y;o[7*j+3]=a.z;o[7*j+4]=b.x;o[7*j+5]=b.y;o[7*j+6]=b.z;}
}
