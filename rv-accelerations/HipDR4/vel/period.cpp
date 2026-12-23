// Weighted single-sinusoid period scan, with an independent constant per instrument.
// Use exact 2x2 normal equations after projecting out the instrument means.
// Re-anchor sin and cos every 256 frequencies to bound cumulative roundoff.
#include <cmath>
#include <vector>
#include <algorithm>
extern "C" double scan(int n, int m, const int *idx,const double *t,const double *v,const double *w,
  double start,double stop,int ngrid,double *peak) {
  const double twopi=2*acos(-1.0),step=(stop-start)/(ngrid-1.);
  std::vector<double> sw(m),sv(m),co(m),si(m),cw(n),ss(n),cc(n),ds(n),dc(n);
  for(int i=0;i<n;i++) {
    sw[idx[i]]+=w[i]; sv[idx[i]]+=w[i]*v[i]; ds[i]=std::sin(twopi*t[i]*step);dc[i]=std::cos(twopi*t[i]*step);
  }
  for(int i=0;i<n;i++) cw[i]=w[i]*(v[i]-sv[idx[i]]/sw[idx[i]]);
  double best=-1;
  for(int j=0;j<ngrid;j++){
    const double f=start+j*step;
    double xx=0,xy=0,yy=0,bx=0,by=0;
    std::fill(si.begin(),si.end(),0.0);std::fill(co.begin(),co.end(),0.0);
    if(!(j%256))for(int i=0;i<n;i++){ss[i]=std::sin(twopi*t[i]*f);cc[i]=std::cos(twopi*t[i]*f);}
    for(int i=0;i<n;i++){
      const double x=cc[i],y=ss[i];
      const int k=idx[i];
      cc[i]=x*dc[i]-y*ds[i];ss[i]=x*ds[i]+y*dc[i];
      xx+=w[i]*x*x;xy+=w[i]*x*y;yy+=w[i]*y*y;bx+=cw[i]*x;by+=cw[i]*y;
      co[k]+=w[i]*x;si[k]+=w[i]*y;
    }
    for(int k=0;k<m;k++){xx-=co[k]*co[k]/sw[k];yy-=si[k]*si[k]/sw[k];xy-=co[k]*si[k]/sw[k];}
    const double det=xx*yy-xy*xy;
    if(det>0 && xx>0 && yy>0 && det>1.e-12*(xx+yy)*(xx+yy)){
      const double p=(yy*bx*bx-2*xy*bx*by+xx*by*by)/det;
      if(p>best){best=p;*peak=f;}
    }
  }
  return best;
}
