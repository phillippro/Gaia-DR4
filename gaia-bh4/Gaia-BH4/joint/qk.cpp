#include <cmath>
using namespace std;
const double c=299792.458, GM=1.32712440018e11,au=149597870.7,tw=2*M_PI;
// t in days, angles in radians; output visible star east,north in au and RV in km/s
extern "C" void calc(int N,int L,int num,double *T,double *X,double *Z,double *meta,double dyn,double red){
for(int l=0;l<L;l++){
 double *p=X+12*l;
 double P=p[0],tp=p[1],e=p[2],w=p[3],K=p[4],ci=p[5],O=p[6],m=p[8],si=sqrt(1-ci*ci);
 if(num==4){e=hypot(p[2],p[3]);w=atan2(p[3],p[2]);tp=(w-p[1])*P/tw;}
 double n=tw/(P*86400),B,eta,ar,er,et=e,ep,k,x,mb,Kr=K,wr=w,A;
 for(int j=0;j<4;j++){
 double mf=pow(Kr*sqrt(1-e*e)/si,3)/(n*GM);
 mb=mf+2*m;for(int it=0;it<6;it++)mb=cbrt(mf*(mb+m)*(mb+m));
 B=mb/(m+mb);eta=B*(1-B);
 double an=cbrt(GM*(m+mb)/(n*n));x=GM*(m+mb)/(an*c*c);
 k=dyn*3*x/(1-e*e);ar=an*(1+dyn*(-3+eta/3)*x);er=e*(1+dyn*(4-1.5*eta)*x);ep=er*(1+dyn*.5*eta*x);
 A=red*c*x*B*(1+B)*e/(1-e*e);
 if(num==4){n=tw/(P*86400)/(1+k);tp=(w/(1+k)-p[1]/(1+k))/(n*86400);}
 if(num==1){Kr=hypot(K*cos(w)-A,K*sin(w));wr=atan2(K*sin(w),K*cos(w)-A);}
 }
 meta[l*5]=mb;meta[l*5+1]=Kr;meta[l*5+2]=wr;meta[l*5+3]=k*n*31557600*206264.806;meta[l*5+4]=A;
 double co=cos(O),so=sin(O);
 for(int j=0;j<N;j++){
 double t=(T[j]-tp)*86400,dt=0,xx=0,yy=0,rv=0;
 for(int rep=0;rep<3;rep++){
 double M=n*(t-dt),E=M+e*sin(M)*(1+e*cos(M));
 for(int b=0;b<9;b++){double d=(E-e*sin(E)-M)/(1-e*cos(E));E-=d;if(fabs(d)<2.e-13)break;}
 double su=sin(E),cu=cos(E),de=n/(1-e*cu),f=E+2*atan2(ep*su,1+sqrt(1-ep*ep)-ep*cu);
 double ph=wr+(1+k)*f,dph=(1+k)*sqrt(1-ep*ep)*de/(1-ep*cu),r=ar*(1-er*cu),dr=ar*er*su*de;
 double D=dyn*.5*eta*(1-2*B)*x;
 double R=B*r+D*ar*er*cu,dR=B*dr-D*ar*er*su*de;
 double cp=cos(ph),sp=sin(ph);
 xx=R*cp;yy=R*sp;dt=yy*si/c;
 rv=si*(dR*sp+R*dph*cp)+A*(cu-e)/(1-e*cu);
 }
 double *z=Z+3*(l*N+j);z[0]=(xx*so+yy*ci*co)/au;z[1]=(xx*co-yy*ci*so)/au;z[2]=rv;
 }
}
}
