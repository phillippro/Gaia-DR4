#include "../orbit.cpp"
#include <cstdio>
#include <cstdlib>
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
int main(int argc,char**argv){
 double m[4];V r[4],v[4];
 for(int i=0;i<4;i++)if(scanf("%lf%lf%lf%lf%lf%lf%lf",m+i,&r[i].x,&r[i].y,&r[i].z,&v[i].x,&v[i].y,&v[i].z)!=7)return 4;
 double A=m[0]+m[1],C=m[2]+m[3],M=A+C,b=m[1]/A,d=m[3]/C;
 R x{r[0]-r[1],v[0]-v[1],G*A},y{r[2]-r[3],v[2]-v[3],G*C};
 R z{r[0]-x.r*b-r[2]+y.r*d,v[0]-x.v*b-v[2]+y.v*d,G*M};
 x.a0=x.axis();y.a0=y.axis();z.a0=z.axis();
 auto cross=[&](double h){
 V ac=z.r+x.r*b-y.r*d,ad=ac+y.r,bc=ac-x.r,bd=bc+y.r;
 V p=inv(ac),q=inv(ad),s=inv(bc),t=inv(bd);
 V a0=p*m[2]+q*m[3],a1=s*m[2]+t*m[3];
 x.v=x.v+(a1-a0)*h;
 y.v=y.v+((p-q)*m[0]+(s-t)*m[1])*h;
 z.v=z.v+(inv(z.r)-(a0*(1-b)+a1*b)*(1/C))*(M*h);
 };
 auto energy=[&](){
 V ac=z.r+x.r*b-y.r*d;
 return -.5*G*(m[0]*m[1]/x.axis()+m[2]*m[3]/y.axis()+A*C/z.axis())+G*(A*C/sqrt(z.r.sq())-m[0]*m[2]/sqrt(ac.sq())-m[0]*m[3]/sqrt((ac+y.r).sq())-m[1]*m[2]/sqrt((ac-x.r).sq())-m[1]*m[3]/sqrt((ac-x.r+y.r).sq()));};
 double h=atof(argv[1]),end=365.25*atof(argv[2]),en=energy(),de=0,dr=0;long N=lround(end/h);h=end/N;
 cross(.5*h);int flag=0;
 for(long j=1;j<=N;j++){
 if((flag=x.drift(h))||(flag=y.drift(h))||(flag=z.drift(h))){printf("%ld %.9g %d %.5g %.5g\n",j,j*h/365.25,flag,de,dr);return 0;}
 if(j%365==0||j==N){
 cross(.5*h);de=max(de,fabs(energy()/en-1));dr=max({dr,fabs(x.axis()/x.a0-1),fabs(y.axis()/y.a0-1),fabs(z.axis()/z.a0-1)});
 if(j<N)cross(.5*h);
 }else cross(h);
 }
 printf("%ld %.9g 0 %.5g %.5g\n",N,end/365.25,de,dr);
}
