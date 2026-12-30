// Compute the resolved sky and historical imaging likelihood once for
// each orbit. The returned velocities are the two node choices of A, in
// km/s, at all dates, including any held-out observations. The Gaussian
// integrals for the instrument noises are evaluated by the caller.
#define BD_EXTRA_PAIR
#define BD_ANCHOR_PAIR
#include "../paired/model.cpp"
extern "C" void sky_stellar(const pairs::Joint* orig,int n,const double* p,int j,int nt,const double* t,
                             double* y,double* v) {
    using namespace two;
    pairs::Joint s=*orig;
    s.rv.clear();s.nr=0;s.nzero=0;
    for(int r=0;r<n;++r,p+=60+s.nc,y+=13,v+=2*nt){
        double m[100]{};
        y[0]=ps_eval(&s,p,j,m);
        if(y[0]<-1.e80)continue;
        for(int i=0;i<4;++i)y[1+i]=m[4+i];
        for(int i=0;i<5;++i)y[5+i]=m[36+i];
        y[10]=m[50];y[11]=m[51];y[12]=m[8];
        const double a=y[6],b=y[7],c=y[8],d=y[9];
        double l=a*a+c*c,h=b*b+d*d,u=a*b+c*d;
        double lam=.5*(l+h+hypot(l-h,2.*u));
        double Z=sqrt(max(0.,lam-l)),W=copysign(sqrt(max(0.,lam-h)),-u);
        if(abs(W)>Z&&W!=0.)Z=-u/W;else if(Z>0.)W=-u/Z;
        double f=KV/y[5],w=p[3]/(1.+p[3]);
        Orbit outer(p[0]*Y,p[1],p[2]);
        Signal star(p+14);
        for(int i=0;i<nt;++i){
            double x,y,dx,dy;
            outer.get(t[i],x,y,dx,dy);
            double base=w*f*(Z*dx+W*dy);
            double sa=(j&1)?star.speed(t[i])*f:0.;
            v[i]=sa-base;v[i+nt]=sa+base;
        }
    }
}
