#include <cmath>
extern "C" void run(double *p,double *t,int nt,double *row,int nr,double *out){
 double n=2*M_PI/exp(p[0]),e=p[1],M=p[2],ci=p[3],si=sqrt(1-ci*ci),so=sin(p[4]),co=cos(p[4]),b=sqrt(1-e*e);
 double X[2000],Y[2000],V[2000],W[2000];
 for(int i=0;i<nt;i++){
 double l=M+n*t[i],E=l+copysign(.85*e,sin(l)),s,c;
 for(int k=0;k<12;k++){s=sin(E);c=cos(E);double d=(E-e*s-l)/(1-e*c);if(fabs(d)<1.e-13)break;E-=d;}
 X[i]=c-e;Y[i]=b*s;V[i]=4740.47*n*b*c/(1-e*c);W[i]=-4740.47*n*s/(1-e*c);}
 double aa=0,ab=0,bb=0,ay=0,by=0,A[15]={},B[15]={};
 for(int k=0;k<nr;k++,row+=19){
 int i=row[0],kind=row[1];double a,b1;
 if(kind==0){a=V[i];b1=W[i];}
 else if(kind==1){
 double u=2.975*(row[4]*so+row[5]*co)/si,v=2.975*ci*(row[4]*co-row[5]*so)/si;
 a=u*X[i]+v*Y[i];b1=-u*Y[i]+v*X[i];}
 else{a=499.005*Y[i];b1=499.005*X[i];}
 a*=row[2];b1*=row[2];aa+=a*a;ab+=a*b1;bb+=b1*b1;ay+=a*row[3];by+=b1*row[3];
 int k0=kind==0?0:kind==1?5:11,k1=kind==0?5:kind==1?11:14;
 for(int j=k0;j<k1;j++){A[j]+=a*row[6+j-k0];B[j]+=b1*row[6+j-k0];}
 }
 for(int j=0;j<14;j++){aa-=A[j]*A[j];ab-=A[j]*B[j];bb-=B[j]*B[j];}
 out[0]=aa;out[1]=ab;out[2]=bb;out[3]=ay;out[4]=by;
}
