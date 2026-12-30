#include <cmath>
#include <algorithm>
using namespace std;
const double G=0.0002959122082855911, tau=2*M_PI;
struct V{double x,y,z;
 V operator+(V b)const{return {x+b.x,y+b.y,z+b.z};}
 V operator-(V b)const{return {x-b.x,y-b.y,z-b.z};}
 V operator*(double b)const{return {x*b,y*b,z*b};}
 double sq()const{return x*x+y*y+z*z;}
};
struct R{V r,v; double mu,a0;
 double axis(){return 1/(2/sqrt(r.sq())-v.sq()/mu);}
 int drift(double h){
 double r0=sqrt(r.sq()),a=1/(2/r0-v.sq()/mu);
 if(!(a>.5*a0 && a<1.5*a0))return 2;
 double u=(r.x*v.x+r.y*v.y+r.z*v.z)/sqrt(mu*a),c=1-r0/a,n=sqrt(mu/a)/a,dt=n*h;
 double E=dt/(1-c),sn,cs;
 for(int j=0;j<12;j++){
 sn=sin(E);cs=cos(E);
 double d=(E-c*sn+u*(1-cs)-dt)/(1-c*cs+u*sn);
 if(fabs(d)<2e-14)break;
 if(j==11)return 3;E-=d;
 }
 double r1=a*(1-c*cs+u*sn);
 if(r0<.005||r1<.005||((c*sn+u*cs)>0 && u<0 && a*(1-sqrt(c*c+u*u))<.005))return 1;
 V nr=r*(1-a/r0*(1-cs))+v*(h+(sn-E)/n);
 v=v*(1-a/r1*(1-cs))-r*(n*a*a*sn/(r0*r1));r=nr;return 0;
 }};
V inv(V d){double r=d.sq();return d*(G/(r*sqrt(r)));}
struct Node{double m,l,r;int i,j;R o;};
template<int N>struct Hier {
 Node a[2*N]; V pos[2*N],vel[2*N],acc[2*N];
 double pot;
 void set(int mode,const double*m,const double*p){
 for(int j=0;j<N;j++)a[j].m=m[j];
 int k=N;
 auto add=[&](int i,int j,int o){
 Node &n=a[k++];n.i=i;n.j=j;n.m=a[i].m+a[j].m;n.l=a[i].m/n.m;n.r=1-n.l;
 const double *b=p+o*6;
 double P=b[0],e=b[1],M=b[2],I=b[3],w=b[4],O=b[5]-w,ax=cbrt(G*n.m*P*P/(tau*tau));
 double E=M;for(int u=0;u<15;u++)E-=(E-e*sin(E)-M)/(1-e*cos(E));
 V l={cos(O),sin(O),0},h={-sin(O)*cos(I),cos(O)*cos(I),sin(I)};
 V x=l*cos(w)+h*sin(w),y=(h*cos(w)-l*sin(w))*sqrt(1-e*e);
 n.o={(x*(cos(E)-e)+y*sin(E))*ax,(y*cos(E)-x*sin(E))*(ax*tau/P/(1-e*cos(E))),G*n.m,ax};return k-1;};
 int A=0,C=2;
 if(mode==32||mode==33)A=add(0,4,3);
 if(mode==23)C=add(2,4,3);
 if(mode==33)C=add(2,5,4);
 A=add(A,1,1);
 if(mode==31)A=add(A,3,2);
 else if(N>=4)C=add(C,3,2);
 add(A,C,0);
 }
 template<bool velocity>void expand(){
 pos[2*N-2]=vel[2*N-2]={};
 for(int k=2*N-2;k>=N;k--){Node&n=a[k];
 pos[n.i]=pos[k]+n.o.r*n.r;pos[n.j]=pos[k]-n.o.r*n.l;
 if(velocity){vel[n.i]=vel[k]+n.o.v*n.r;vel[n.j]=vel[k]-n.o.v*n.l;}}
 }
 int kick(double h){
 expand<false>();
 for(int i=0;i<N;i++)acc[i]={};
 for(int i=0;i<N;i++)for(int j=0;j<i;j++){
 V d=pos[i]-pos[j];double r=d.sq();if(r<.000025||r>400)return 1;
 V g=d*(G/(r*sqrt(r)));acc[i]=acc[i]-g*a[j].m;acc[j]=acc[j]+g*a[i].m;}
 for(int k=N;k<=2*N-2;k++){
 Node &n=a[k];acc[k]=acc[n.i]*n.l+acc[n.j]*n.r;
 n.o.v=n.o.v+(acc[n.i]-acc[n.j]+inv(n.o.r)*n.m)*h;}
 return 0;}
 int drift(double h){for(int k=N;k<=2*N-2;k++){int flag=a[k].o.drift(h);if(flag)return flag;}return 0;}
 double energy(){expand<true>();double e=0;for(int i=0;i<N;i++){
 e+=.5*a[i].m*vel[i].sq();for(int j=0;j<i;j++)e-=G*a[i].m*a[j].m/sqrt((pos[i]-pos[j]).sq());}return e;}
};
template<int N>int run(int mode,const double*m,const double*p,const double*t,int nt,double*out,double h,double years){
 Hier<N> s;
 if(years>0){
 s.set(mode,m,p);double en=s.energy(),de=0,da=0;
 long L=lround(years*365.25/h);h=years*365.25/L;
 int flag=s.kick(.5*h);
 for(long j=1;j<=L;j++){
 out[0]=j*h/365.25;
 if(flag||(flag=s.drift(h)))return flag;
 if(j%503==0||j==L){
 if((flag=s.kick(.5*h)))return flag;
 de=max(de,fabs(s.energy()/en-1));
 for(int k=N;k<=2*N-2;k++)da=max(da,fabs(s.a[k].o.axis()/s.a[k].o.a0-1));
 out[1]=de;out[2]=da;
 if(j<L)flag=s.kick(.5*h);
 }else flag=s.kick(h);
 }return 0;}
 int mid=lower_bound(t,t+nt,0.)-t;
 for(int sign:{1,-1}){
 s.set(mode,m,p);double now=0;
 for(int j=sign==1?mid:mid-1;j>=0&&j<nt;j+=sign){
 double delta=t[j]-now;int count=max(1,(int)ceil(fabs(delta)/h));double hh=delta/count;
 if(s.kick(.5*hh))return 1;
 for(int z=0;z<count;z++)if(s.drift(hh)||s.kick(z==count-1?.5*hh:hh))return 1;
 s.template expand<true>();
 for(int k=0;k<N;k++){double*b=out+3*(j*N+k);b[0]=s.pos[k].x;b[1]=s.pos[k].y;b[2]=s.vel[k].z*1731.4568368;}
 now=t[j];}}
 return 0;}
extern "C" int solve(int mode,const double*m,const double*p,const double*t,int nt,double*out,double h,double years){
 #define call(n) run<n>(mode,m,p,t,nt,out,h,years)
 switch(mode){case 3:return call(3);case 31:case 22:return call(4);case 23:case 32:return call(5);default:return call(6);}}

