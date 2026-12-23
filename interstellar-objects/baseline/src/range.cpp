// Short arc likelihood on a grid in log range and relative line-of-sight speed.
// Tangential state solved by iterated weighted differential corrections.
#include <cmath>
#include <algorithm>
#include <vector>
using namespace std;
constexpr double K=0.0002959122082855911, c=173.14463267424, k=1731.4568368, mas=206264806.24709636;
struct Vec{double x,y,z;
 Vec operator+(Vec b)const{return{x+b.x,y+b.y,z+b.z};}
 Vec operator-(Vec b)const{return{x-b.x,y-b.y,z-b.z};}
 Vec operator*(double a)const{return{x*a,y*a,z*a};}
 double dot(Vec b)const{return x*b.x+y*b.y+z*b.z;}
};
struct Obs{double t;Vec O;double x,y,a,b,d;};
struct Model{double X,Y,s,dt;};
// solar acceleration through snap. This is a local expansion, not a long-term integrator.
extern "C" void calc(int N, int M, const Obs *obs,const double *ref,const double *grid, double *out){
 Vec G={ref[0],ref[1],ref[2]},W={ref[3],ref[4],ref[5]};
 vector<Model> design(N);
 for(int it=0;it<M;it++,out+=10){
  double rho=exp(grid[2*it]),vr=grid[2*it+1]/k;
  Vec R=G+Vec{0,0,rho},V=W+Vec{rho*ref[6],rho*ref[7],vr};
  out[0]=1e99;out[1]=0;
  double logdet=0,chi=0;
  for(int iter=0;iter<5;iter++){
   double r2=R.dot(R), h=R.dot(V)/r2,g=K/(r2*sqrt(r2)),f=V.dot(V)/r2;
   Vec A=R*(-g),J=(V-R*(3*h))*(-g),S=V*(6*g*h)+R*(g*(3*f-15*h*h-2*g));
   double L[4][4]={},z[4]={};chi=0;
   for(int i=0;i<N;i++){
    const Obs &o=obs[i];
    double dt=o.t;Vec q;
    for(int j=0;j<3;j++){
     q=R-o.O+(V+(A*.5+(J*(1./6)+S*(dt/24))*dt)*dt)*dt;
     if(j<2)dt=o.t-(sqrt(q.dot(q))-rho)/c;
    }
    if(q.z<=0){chi=1e99;break;}
    double u=o.x-mas*q.x/q.z,v=o.y-mas*q.y/q.z,scale=rho/q.z;
    chi+=u*u*o.a+2*u*v*o.b+v*v*o.d;
    double col[2]={scale,scale*dt};
    for(int m=0;m<2;m++){
     z[m]+=col[m]*(o.a*u+o.b*v); z[m+2]+=col[m]*(o.b*u+o.d*v);
     for(int l=0;l<2;l++){
      double val=col[m]*col[l];
      L[m][l]+=val*o.a;L[m+2][l]+=val*o.b;L[m+2][l+2]+=val*o.d;
     }
    }
   }
   if(chi>=1e98)break;
   logdet=0;
   for(int i=0;i<4;i++){
    for(int j=0;j<=i;j++){
     double v=L[i][j];for(int l=0;l<j;l++)v-=L[i][l]*L[j][l];
     if(i==j){L[i][j]=sqrt(max(1e-28,v));logdet+=log(L[i][j]);}
     else L[i][j]=v/L[j][j];
    }
    for(int l=0;l<i;l++)z[i]-=L[i][l]*z[l];z[i]/=L[i][i];
   }
   if(iter==4 || (iter>0 && z[0]*z[0]+z[1]*z[1]+z[2]*z[2]+z[3]*z[3]<1e-6))break;
   for(int i=3;i>=0;i--){for(int l=i+1;l<4;l++)z[i]-=L[l][i]*z[l];z[i]/=L[i][i];}
   R=R+Vec{z[0],z[2],0}*(rho/mas); V=V+Vec{z[1],z[3],0}*(rho/mas);
  }
  if(!isfinite(chi)||chi>1e97)continue;
  out[0]=chi;out[1]=logdet;out[2]=V.dot(V)*k*k;out[3]=(V.dot(V)-2*K/sqrt(R.dot(R)))*k*k;
  out[4]=R.x;out[5]=R.y;out[6]=R.z;out[7]=V.x;out[8]=V.y;out[9]=V.z;
 }
}
