// C++17, units day, AU, mas, km/s, solar radii, ppm. Primary moves away at positive RV.
#include <cmath>
#include <algorithm>
#include <array>
using namespace std;
const double pi=acos(-1.),tw=2*pi, au=149597870.7, rs=695700.,c=299792.458;
inline double sq(double x){return x*x;}
inline double add(double x,double y){return max(x,y)+log1p(exp(-abs(x-y)));}
struct Orbit{
 double P,T,h,k,ci,node,K,m,r,ja,jv,r2,light,ld;
 double e,q,a,a1,si,co,so,rt,mp,tc[2],b[2],tau[2],z[2],tp,amp;
 double comp(double f){double E=atan2(rt*sin(f),e+cos(f));return E-e*sin(E);}
 Orbit(const double *p,bool A,bool ns){
 P=p[0]; T=p[1];h=p[2];k=p[3];ci=p[4];node=p[5]*pi/180;K=p[6];m=p[7];r=p[8];ja=p[9];jv=p[10];r2=p[11];light=p[12];ld=p[13];
 e=hypot(h,k);double w=atan2(k,h);so=sin(w);co=cos(w);rt=sqrt(1-e*e);si=sqrt(1-ci*ci);
 a1=K*P*86400*rt/(tw*si*au);
 double fm=pow(a1,3)*sq(365.2568983/P)/m;
 q=1.45;
 for(int j=0;j<9;j++){double g=q*q*q/sq(1+q); q=max(0.05,q-(g-fm)*q*(1+q)/g/(3+q));}
 a=a1*(1+q)/q;
 if(!A)r2=ns?0.:.0112*sqrt(max(0.,pow(1.44/(m*q),2./3)-pow(m*q/1.44,2./3)));
 double d[2];
 for(int j=0;j<2;j++){
   double u=(j?-1:1)*pi/2;
   for(int it=0;it<3;it++){
    double s=sin(u),cc=cos(u),g=e*sin(u-w)/(1+e*cos(u-w)),l=1-sq(si*s);
    u-=(g*l-si*si*s*cc)/((e*cos(u-w)+e*e)*l/sq(1+e*cos(u-w))-2*g*si*si*s*cc+si*si*(s*s-cc*cc));
   }
   double sep=a*rt*rt/(1+e*cos(u-w));
   z[j]=sep*sin(u)*si;
   b[j]=sep*au/(r*rs)*hypot(cos(u),sin(u)*ci);
   tau[j]=P*rt*r*rs/(tw*a*au*hypot(sin(u)+k,(cos(u)+h)*ci));
   // Apparent conjunction of retarded positions, first order in v/c.
   d[j]=P*comp(u-w)/tw+z[j]*(q-1)/(q+1)*au/c/86400;
 }
 tp=T-d[A?1:0];
 for(int j=0;j<2;j++){
  double ref=A?(j?3266.8142:3271.875553):(j?3679.654413+P/2:3679.654413);
  tc[j]=tp+d[j]+P*nearbyint((ref-tp-d[j])/P);
 }
 amp=1.e6*(2*8.490e-6*m*q*z[0]*au/rs-r2*r2)/(r*r*(1-ld/3));
 }
 // Return primary coordinates in orbital plane, rotated by argument of periastron.
 inline double uv(double t,double &u,double &v){
  const double M=tw*(t-tp)/P;double E=M+e*sin(M);double s,cs;
  for(int j=0;j<3;j++){s=sin(E);cs=cos(E);E-=(E-e*s-M)/(1-e*cs);}
  s=sin(E);cs=cos(E);u=(cs-e)*co-rt*s*so;v=(cs-e)*so+rt*s*co;
  return h+u/(1-e*cs);
 }
};
// Integrate the four tangent-plane offsets and motions with flat priors.
// Parallax occurs in the annual and binary signals and is integrated simultaneously.
double linear(double B[6][6],double *sol){
 double l=0.;
 for(int j=0;j<5;j++){
   if(B[j][j]<=0)return -1e90;
   l-=.5*log(B[j][j]);
   for(int i=j+1;i<=5;i++){
     double x=B[j][i]/B[j][j];
     for(int k=i;k<=5;k++)B[i][k]-=x*B[j][k];
   }
 }
 for(int i=4;i>=0;i--){double x=B[i][5]; for(int k=i+1;k<=4;k++)x-=B[i][k]*sol[k];sol[i]=x/B[i][i];}
 return l-.5*B[5][5];
}
double sky(Orbit &o,const double *a,int n,double *res){
 double A[2][6][6]={},cn=cos(o.node),sn=sin(o.node),ll=0.;
 double aph=o.a1-o.light*o.a;
 for(int j=0;j<n;j++,a+=7){
   double u,v;o.uv(a[0],u,v);
   double s=a[1],cosa=a[2],dt=a[3],w=1/(sq(a[6])+sq(o.ja));ll+=.5*log(w);
   double x=aph*u*(s*sn+cosa*cn),y=aph*v*o.ci*(s*cn-cosa*sn);
   for(int m=0;m<2;m++){
     double z[6]={s,cosa,s*dt,cosa*dt,a[4]+x+(m?-y:y),a[5]};
     for(int h=0;h<6;h++){double f=z[h]*w;for(int k=h;k<6;k++)A[m][h][k]+=f*z[k];}
   }
 }
 double sp[2][5];double l=linear(A[0],sp[0]),r=linear(A[1],sp[1]);
 res[0]=exp(r-add(l,r));res[1]=sp[r>l][4];
 return ll+add(l,r)-log(2.);
}
double velocities(Orbit &o,const double *v,int n,double *res){
 double sums[3][3]={};double ll=0.;
 for(int i=0;i<n;i++,v+=4){
    int g=int(v[3]);
    double u,y;double model=o.uv(v[0],u,y);
    if(g)model=o.uv(v[0]-o.a1*o.si*y*au/c/86400,u,y);
    double d=v[1]-o.K*model;
    double w=1/(sq(v[2])+sq(g?o.jv:.8));
    sums[g][0]+=w;sums[g][1]+=d*w;sums[g][2]+=d*d*w;ll+=.5*log(w);
 }
 for(int g=0;g<3;g++){
   double *s=sums[g];
   res[g]=s[0]?s[1]/s[0]:0.;
   if(s[0])ll-=.5*(log(s[0])+s[2]-s[1]*res[g]);
 }
 return ll;
}
inline double anti(double v,double chord){
 return .5*(v*sqrt(max(0.,chord*chord-v*v))+chord*chord*asin(clamp(v/chord,-1.,1.)));
}
// Ppm amplitude is removed from the basis. For back eclipse use a straight stellar limb.
void moments(Orbit &o, const double *p, double *res){
 double d[2]={},h[2]={};
 while(p[0]>0){
    int n=int(p[0]),j=int(p[1]);double t=o.tc[j]+p[2]*o.P-p[3],dil=p[4];
    const double *x=p+5,*w=x+n,*Y=w+n,*W=Y+n;
    p+=5+3*n+n*n;
    double b=o.b[j],tau=o.tau[j],rr=o.r2/o.r;
    if(b>=1+(j?rr:0))continue;
    double chord=sqrt(max(0.,1-b*b)),hw=tau*sqrt(max(0.,sq(1+(j?rr:0))-b*b));
    int l=lower_bound(x,x+n,t-hw-.012)-x,r=upper_bound(x+l,x+n,t+hw+.012)-x;
    double y[512];
    for(int i=l;i<r;i++){
      double a=x[i]-t;
      if(!j){
        double L=clamp((a-.5*w[i])/tau,-chord,chord),R=clamp((a+.5*w[i])/tau,-chord,chord);
        y[i]=dil*tau/w[i]*((1-o.ld)*(R-L)+o.ld*(anti(R,chord)-anti(L,chord)));
      }else{
        double f=0;
        if(abs(a)+.5*w[i]<tau*sqrt(max(0.,sq(1-rr)-b*b)))f=1;
        else if(abs(a)-.5*w[i]<hw){
          for(int k=0;k<11;k++){
            double z=(1-sqrt(b*b+sq((a+w[i]*((k+.5)/11-.5))/tau)))/rr;
            f+=(z>=1?1:(z<=-1?0:.5+(asin(z)+z*sqrt(1-z*z))/pi))/11.;
          }
        }
        y[i]=-dil*f;
      }
      d[j]+=Y[i]*y[i];
    }
    for(int i=l;i<r;i++){
       const double *row=W+n*i;double z=0.;for(int k=l;k<r;k++)z+=row[k]*y[k];
       h[j]+=z*y[i];
    }
 }
 res[0]=d[0];res[1]=h[0];res[2]=d[1];res[3]=h[1];
}
// mode 0 = dynamics, 1 = free pulse, 2 = WD, 3 = point lens, 4 = back eclipse only.
extern "C" void batch(int n,int A,int mode,const double *params,int na,const double *ast,int nv,const double *rv,const double *tess,double *out){
 for(int i=0;i<n;i++,params+=14,out+=25){
    Orbit o(params,A,mode==3);
    out[0]=sky(o,ast,na,out+1);out[3]=velocities(o,rv,nv,out+4);
    out[7]=o.q*o.m;out[8]=o.a;out[9]=o.tc[0];out[10]=o.tc[1];out[11]=o.b[0];out[12]=o.b[1];out[13]=o.tau[0];out[14]=o.tau[1];out[15]=o.amp;
    out[16]=o.tp;out[17]=o.r2;out[18]=o.z[0];out[19]=o.a1;out[20]=o.e;
    if(mode)moments(o,tess,out+21);
 }
}
