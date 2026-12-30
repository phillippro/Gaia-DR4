// Conditional likelihood scores from three-minute, finite-exposure light curves.
#include <cmath>
#include <cstdint>
#include <algorithm>
#include <random>
using namespace std;
constexpr int MAXK=60, R=4;
static double primitive(double x,double u,double chord) {
  double a=max(-1.,min(1.,x));
  return ((1-u)*a+.5*u*chord*(a*sqrt(max(0.,1-a*a))+asin(a)))/(1-u+u*chord);
}
static double pulse(double dt,double dur,double u,double b) {
  if(fabs(dt)>.5*dur+1.5)return 0;
  double g=sqrt(max(0.,1-b*b));
  return dur/6*(primitive((2*dt+3)/dur,u,g)-primitive((2*dt-3)/dur,u,g));
}
struct RNG {
  mt19937_64 gen;normal_distribution<double> dist;
  RNG(uint64_t seed):gen(seed){}
  double z(){return dist(gen);}
};
// Input per trial: first center, #bins, true displacement, duration, impact, LD,
// peak ppm, gap start/bin count, white, red, dilution, offset step RMS, degree.
// Output: information, true-signal projection, four independent noise projections.
extern "C" void simulate(int n,int K,int idx,int cycle,uint64_t seed,
                        const double *cfg,const double *bank,float *out) {
 const double phi=exp(-3./45), beta=sqrt(1-phi*phi);
 for(int r=0;r<n;r++){
  auto p=cfg+14*r;
  int length=int(p[1]),ga=int(p[7]),gb=int(p[7]+p[8]);
  if(length<1)continue;
  auto start=seed+uint64_t(1000003)*r+uint64_t(cycle)*3141592653ULL;
  RNG rng(start+idx*100019),shared(start+999983);
  double offset[R],slope[R],shift[R],red[R]={},common[R]={};
  for(int j=0;j<R;j++){
    offset[j]=3000*rng.z(); slope[j]=800*rng.z();shift[j]=p[12]*rng.z();
  }
  const int M=int(p[13])+1,L=M+1+R;
  alignas(64) double state[MAXK+8]={}, vals[MAXK+8]={};
  double raw[8][MAXK]={}, base[8][3]={}, diag[MAXK]={};
  double var=p[10]*p[10],vw=p[9]*p[9]/3.,vr=var;
  int count=0;
  for(int k=0;k<length;k++){
   double x=p[0]+3*k,xi=2.*k/length-1;
   vals[0]=1;vals[1]=xi;vals[2]=xi*xi;
   vals[M]=p[11]*pulse(x-p[2],p[3],p[5],p[4]);
   for(int j=0;j<R;j++){
     red[j]=phi*red[j]+(k==0?1:beta)*rng.z();
     if(idx>=5)common[j]=phi*common[j]+(k==0?1:beta)*shared.z();
     double ou=idx>=5?sqrt(.45)*common[j]+sqrt(.55)*red[j]:red[j];
     vals[M+1+j]=offset[j]+slope[j]*xi+sqrt(vw)*rng.z()+p[10]*ou+(k>=gb?shift[j]:0);
   }
   if(k>=ga && k<gb){
     var=phi*phi*var+(1-phi*phi)*vr;
     for(int f=0;f<L+K;f++)state[f]*=phi;
     continue;
   }
   count++;
   for(int h=0;h<K;h++) vals[L+h]=p[11]*pulse(x-bank[2*h],bank[2*h+1],.56,.5);
   // Exact scalar Kalman innovations for the assumed marginal OU + white noise.
   double inv=1/sqrt(var+vw),gain=var/(var+vw);
   for(int f=0;f<L+K;f++){
    double e=vals[f]-state[f];state[f]=phi*(state[f]+gain*e);vals[f]=e*inv;
   }
   var=phi*phi*var*(1-gain)+(1-phi*phi)*vr;
   for(int f=0;f<L;f++){
     for(int a=0;a<M;a++)base[f][a]+=vals[f]*vals[a];
     for(int h=0;h<K;h++)raw[f][h]+=vals[f]*vals[L+h];
   }
   for(int h=0;h<K;h++)diag[h]+=vals[L+h]*vals[L+h];
  }
  if(count<15)continue;
  // Per-stream offset and polynomial projected out by the Schur complement.
  for(int a=0;a<M;a++){
    double pivot=base[a][a];if(pivot<=1e-18)continue;
    for(int h=0;h<K;h++)diag[h]-=raw[a][h]*raw[a][h]/pivot;
    for(int f=a+1;f<M+1+R;f++){
      double b=base[f][a]/pivot;
      for(int h=0;h<K;h++)raw[f][h]-=b*raw[a][h];
      for(int j=a+1;j<M;j++)base[f][j]-=b*base[a][j];
    }
  }
  auto y=out+r*K*(2+R);
  for(int h=0;h<K;h++){
   if(diag[h]<1e-11)continue;
   y[h]=diag[h]*1.e6;
   y[K+h]=raw[M][h]*1000*p[6];
   for(int j=0;j<R;j++)y[(2+j)*K+h]=raw[M+1+j][h]*1000;
  }
 }
}
