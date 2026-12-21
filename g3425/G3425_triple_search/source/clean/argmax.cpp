#include <cmath>
#include <algorithm>
extern "C" void runbank(int N,int n,int f,const int * __restrict I,const float * __restrict scales,const float * __restrict D,float * __restrict out) {
 const int B=64;
 #pragma omp parallel
 {
 alignas(64) float res[B]; alignas(64) float ix[B];
 #pragma omp for schedule(static)
 for(int k=0;k<N/B;k++){
  const float* __restrict m=D+k*f*B;
  for(int j=0;j<B;j++)res[j]=-1e12f,ix[j]=0;
  for(int i=0;i<n;i++){
    const int *q=I+6*i;
    const float* a=m+B*q[0];const float* b=m+B*q[1];const float* c=m+B*q[2];
    const float* d=m+B*q[3];const float* e=m+B*q[4];const float* g=m+B*q[5];
    float s=scales[i];
    #pragma omp simd
    for(int j=0;j<B;j++){
     float v=(a[j]+b[j]+c[j]+d[j]+e[j]+g[j])*s;
     ix[j]=v>res[j]?float(i):ix[j];res[j]=std::max(res[j],v);
    }
  }
  for(int j=0;j<B;j++)out[k*B+j]=res[j],out[N+k*B+j]=ix[j];
 }
 }
}
