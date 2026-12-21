#include <cmath>
#include <algorithm>
extern "C" void run(double*p,double*t,int n,double*out){
 double pi=145.575,K=39.478417604357*pi*pi*pi;
 auto acc=[&](double*r,double*a){
 for(int k=0;k<9;k++)a[k]=0;
 a[0]=p[15]-.00066;a[1]=p[16]-.00047;
 for(int i=0;i<3;i++)for(int j=i+1;j<3;j++){
 double s=0,d[3];for(int k=0;k<3;k++){d[k]=r[3*j+k]-r[3*i+k];s+=d[k]*d[k];}
 double b=K/(s*sqrt(s));
 for(int k=0;k<3;k++){a[3*i+k]+=b*d[k]*p[j];a[3*j+k]-=b*d[k]*p[i];}
 }};
 for(int dir=-1;dir<=1;dir+=2){
 double r[9]={0,0,0,p[3],p[4],p[11]*pi,p[5],p[6],(p[11]+p[13])*pi};
 double v[9]={0,0,0,p[7],p[8],p[12]*pi,p[9],p[10],(p[12]+p[14])*pi};
 double u=0,a[9],b[9],c[9],d[9],q[9];acc(r,a);
 for(int j=0;j<n;j++){
 if((t[j]<0?-1:1)!=dir)continue;
 int nn=std::max(1,int(ceil(fabs(t[j]-u)/.12)));double h=(t[j]-u)/nn;u=t[j];
 for(int step=0;step<nn;step++){
 for(int k=0;k<9;k++)q[k]=r[k]+v[k]*h*.5;
 acc(q,b);
 for(int k=0;k<9;k++)q[k]+=a[k]*h*h*.25;
 acc(q,c);
 for(int k=0;k<9;k++)q[k]=r[k]+v[k]*h+b[k]*h*h*.5;
 acc(q,d);
 for(int k=0;k<9;k++){r[k]+=v[k]*h+(a[k]+b[k]+c[k])*h*h/6;v[k]+=(a[k]+2*b[k]+2*c[k]+d[k])*h/6;}
 acc(r,a);
 }
 for(int k=0;k<9;k++)out[9*j+k]=r[k];
 }
 }
}
