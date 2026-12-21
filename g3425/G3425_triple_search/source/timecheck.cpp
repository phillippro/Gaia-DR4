#include <cmath>
#include <algorithm>
extern "C" void periods(int nb, int n, int nv, int np, const int* perm, const int* tracks, const float* wt, const float* amplitude, const float* gram, const float* dots, float* out) {
 #pragma omp parallel for schedule(static)
 for(int ip=0;ip<np;ip++){
 const int *p=perm+ip*6;
 for(int k=0;k<nb;k++){
 const float *M=gram+k*3*nv*nv;const float *y=dots+k*6*nv;
 float best=-9e8; int at=0;
 for(int j=0;j<n;j++){
  const int *t=tracks+6*(k*n+j);
  float sum=0.0f, g=0.0f;
  for(int a=0;a<6;a++){
    int va=t[p[a]];sum+=y[a*nv+va];
    for(int b=a;b<6;b++){
     int b0=va*nv+t[p[b]],i=a*6+b;
     g+=(a==b?1.f:2.f)*(wt[i]*M[b0]+wt[i+36]*M[nv*nv+b0]+wt[i+72]*M[2*nv*nv+b0]);
    }
  }
  float val=sum/std::max(amplitude[k],sqrtf(std::max(g,0.f)));
  if (val>best){best=val;at=j;}
 }
 out[2*(ip*nb+k)]=best;out[2*(ip*nb+k)+1]=at;
 }
 }
}
