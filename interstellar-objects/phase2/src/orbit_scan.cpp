// Independent MPCORB pre-identification. Positions of the Sun and eight planetary
// systems are barycentric in au on a half-day grid. All state epochs are midnight TT.
#include <cmath>
struct v3 {
 double x,y,z;
 v3 operator+(v3 q) const {return {x+q.x,y+q.y,z+q.z};}
 v3 operator-(v3 q) const {return {x-q.x,y-q.y,z-q.z};}
 v3 operator*(double k) const {return {x*k,y*k,z*k};}
 double norm2() const {return x*x+y*y+z*z;}
};
v3 acc(v3 p,const v3 *body,const double* mu){
 v3 a={0,0,0};for(int j=0;j<9;j++){
  auto d=body[j]-p;double r=d.norm2();a=a+d*(mu[j]/(r*sqrt(r)));
 }return a;
}
extern "C" void step(int N,const int* epoch,int end,v3 *state,const v3 *bodies,const double *mu){
 for(int i=0;i<N;i++){
  v3 p=state[2*i],v=state[2*i+1];
  int s=epoch[i]<end?1:-1;
  for(int t=epoch[i];t!=end;t+=s){
   auto b=bodies+18*t;v3 u1=v*s,a1=acc(p,b,mu)*s;
   v3 u2=(v+a1*.5)*s,a2=acc(p+u1*.5,b+9*s,mu)*s;
   v3 u3=(v+a2*.5)*s,a3=acc(p+u2*.5,b+9*s,mu)*s;
   v3 u4=(v+a3)*s,a4=acc(p+u3,b+18*s,mu)*s;
   p=p+(u1+u2*2+u3*2+u4)*(1./6.);v=v+(a1+a2*2+a3*2+a4)*(1./6.);
  }
  state[2*i]=p;state[2*i+1]=v;
 }
}
