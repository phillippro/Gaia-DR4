// Analytic averaging of a trapezoid over a rectangular integration.
// Flux, transit basis and nuisance columns are already whitened.
#include <cmath>
#include <algorithm>
using namespace std;
static inline double primitive(double t,double ingress) {
    return t<=0.?0.:t>=ingress?t-.5*ingress:.5*t*t/ingress;
}
extern "C" int tri_pulse(int m,int n,int k,int orbit,double exposure,
        const double* x,const double* data,double* stats){
    if(m<=0||n<=0||k<2||k>10)return 1;
    const int D=3+k;
    for(int i=0;i<m;i++,x+=4,stats+=2){
        const double center=x[0]+orbit*x[1],d=x[2]*.5,tau=x[3];
        if(d<=tau||tau<=0.||d-tau<.5*exposure)return 2;
        const double mid=d-.5*exposure;
        const double* f=data;
        int lo=0,hi=n;
        while(lo<hi){
            int j=(lo+hi)>>1;
            if(data[j*D]<center-d-.5*exposure)lo=j+1;else hi=j;
        }
        f+=lo*D;
        double a=0.,b=0.,z[10]{};
        for(int j=lo;j<n;j++,f+=D){
            const double t=f[0]-center;
            if(t>=d+.5*exposure)break;
            const double u=mid-abs(t);
            const double y=(u>=tau?1.:(primitive(u+exposure,tau)-primitive(u,tau))/exposure)*f[1];
            a+=y*y;b-=y*f[2];
            for(int l=0;l<k;l++)z[l]+=f[3+l]*y;
        }
        for(int l=0;l<k;l++)a-=z[l]*z[l];
        stats[0]+=a;stats[1]+=b;
    }
    return 0;
}
