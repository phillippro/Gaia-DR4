#include <cmath>
using namespace std;
const double c=299792.458, GM=1.32712440018e11,au=149597870.7,tw=2*M_PI;
// t in days, angles in radians; output visible star east,north in au and RV in km/s
extern "C" void calc(int N,int L,int num,double *T,double *X,double *Z,double *meta,double dyn,double red){
for(int l=0;l<L;l++){
 double *p=X+16*l;
 double P=p[0],tp=p[1],e=p[2],w=p[3],K=p[4],ci=p[5],O=p[6],m=p[8],si=sqrt(1-ci*ci);
 if(num==4){e=hypot(p[2],p[3]);w=atan2(p[3],p[2]);tp=(w-p[1])*P/tw;}
 double n=tw/(P*86400),B,eta,ar,er,et=e,ep,k,x,mb,Kr=K,wr=w,A;
 for(int j=0;j<4;j++){
 double mf=pow(Kr*sqrt(1-e*e)/si,3)/(n*GM);
 mb=mf+2*m;for(int it=0;it<6;it++)mb=cbrt(mf*(mb+m)*(mb+m));
 B=mb/(m+mb);eta=B*(1-B);
 double an=cbrt(GM*(m+mb)/(n*n));x=GM*(m+mb)/(an*c*c);
 k=dyn*3*x/(1-e*e)+p[15]*P/(360*365.25);ar=an*(1+dyn*(-3+eta/3)*x);er=e*(1+dyn*(4-1.5*eta)*x);ep=er*(1+dyn*.5*eta*x);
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
extern "C" void phot(int L,double*X,double*Z,double*meta,double*times,double*sh,double*sig,double*D,double*ans,int lens,int keep){
 for(int j=0;j<L;j++){
 double*p=X+16*j,P=p[0],lambda=p[1],e=hypot(p[2],p[3]),w=atan2(p[3],p[2]),K=p[4],ci=p[5],si=sqrt(1-ci*ci),m=p[8],R=p[11],dil=p[14],bh=meta[5*j],q=bh/m;
 double a=cbrt(GM*(m+bh)*pow(P*86400/tw,2))/695700,rad=R/a;
 double alpha1=15*.55*2.36/(32*2.45),alpha2=3*15.55*1.36/(20*2.45);
 double numc=0,nums=0,prec=0;double rate=meta[5*j+3]/206264.806/365.25,ssq=0;
 for(int l=0;l<8;l++){
  double t=times[4*l],exp=times[4*l+1],s=times[4*l+2],base=tw*(4498.064-1000)/P+lambda+tw*(t-4498.064)*(1/P-1/1.8777948),om=w+rate*(t-1000);
  double res[96],coef[9]={};int contact=0; double peak=0;
  for(int i=0;i<96;i++){
   double z=base+tw*i/96;
   double M=z-om-K/c*sin(z),E=M;
   for(int it=0;it<3;it++)E-=(E-e*sin(E)-M)/(1-e*cos(E));
   double sep=1-e*cos(E),u=E+2*atan2(e*sin(E),1+sqrt(1-e*e)-e*cos(E))+om;
   double cp=sin(u),sp=-cos(u),h=rad/sep;
   double ell=q*h*h*h*(alpha1*h*((4*si-5*si*si*si)*cp-5./3*si*si*si*(4*cp*cp*cp-3*cp))-alpha2*si*si*(2*cp*cp-1)+alpha2*(2./3-si*si));
   double beam=-3.8*K/c*(cos(u)+e*cos(om));
   double sl=0;
   if(lens>0&&cp>0&&fabs(sp)<.18){
    for(int k=0;k<7;k++){
     double phi=u+((k-3.)/7)*tw/96+((k*3%7)-3.)/7*tw*exp/P;
     double b2=(1-pow(si*sin(phi),2))/(h*h);
     if(b2<1){
      sl+=8*GM*bh*a*sep*si*cp/(c*c*R*R*695700)*(0.45+.55*sqrt(1-b2))/(1-.55/3)/7;
     }
    }
   }
   double pred=1000*dil*(ell+beam+sl);
   if(keep)Z[(j*8+l)*96+i]=pred;
   res[i]=D[l*96+i]-pred;
   for(int k=0;k<9;k++)coef[k]+=res[i]*sh[9*i+k];
  }
  double epoch=0;
  for(int i=0;i<96;i++)epoch+=res[i]*res[i];
  for(int k=0;k<9;k++){
   double extra=sig[9*l+k];epoch-=coef[k]*coef[k]*extra*extra/(s*s+extra*extra);
  }
  if(lens==2){double v=s*s+sig[9*l+5]*sig[9*l+5];numc+=coef[5]/v;nums+=coef[6]/v;prec+=1/v;}ssq+=epoch/(s*s);
 }
 if(lens==2)ssq-=(numc*numc+nums*nums)/(prec+1/(.35*.35*48));ans[j]=-.5*ssq;
 }
}
