// Sum projected inner products for a grid of common velocity offsets.
// All velocities in km/s. Input and output rows are ordered xy, xx.
#include <math.h>
extern "C" int shift(int n,int m,int nG,int step,int base,int nv,const double *s,const double *v,double *y){
  for(int k=0;k<nv;k++){
    auto p=y+2*k*nG;
    for(int j=0;j<2*nG;j++)p[j]=0.;
    for(int i=0;i<n;i++){
      double u=v[k*n+i]*4.;
      if(!(fabs(u)<m))return 1;
      int a=(int)floor(u); double f=u-a;
      double b[4]={-f*(f-1)*(f-2)/6.,(f+1)*(f-1)*(f-2)/2.,-(f+1)*f*(f-2)/2.,(f+1)*f*(f-1)/6.};
      a+=base;
      if(a<1 || a+2+(nG-1)*step>=m)return 2;
      for(int l=0;l<2;l++){
        auto r=s+(2*i+l)*m+a;
        auto q=p+l*nG;
        for(int j=0;j<nG;j++){
          int h=j*step;
          q[j]+=b[0]*r[h-1]+b[1]*r[h]+b[2]*r[h+1]+b[3]*r[h+2];
        }
      }
    }
  }
  return 0;
}
