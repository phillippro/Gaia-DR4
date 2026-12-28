// Fast 7-parameter, single-dark-companion likelihood for compressed Gaia transits.
// A change of orientation convention leaves the sign-free plane statistic invariant.
#include <math.h>
void evaluate_orbits(int n, const double* a, int np, const double* x,
        const double* config, double* result) {
    const double pi=3.14159265358979323846;
    const double min_logp=config[0],range_p=config[1],min_logm=config[2],range_m=config[3];
    const double ms=config[4],scale=config[5],base=config[6],var=config[7],emax=config[8];
    for(int j=0;j<np;j++){
        const double *p=x+7*j;
        double period=exp(min_logp+range_p*p[0]),ecc=emax*p[1],ci=2*p[2]-1;
        double mass=exp(min_logm+range_m*p[3])*0.000954588;
        double n0=2*pi/period,f=sqrt(1-ecc*ecc),alpha=scale*mass*pow(period/(ms+mass),2./3.);
        double M0=2*pi*(p[4]-p[5]),w=2*pi*p[5],O=2*pi*p[6];
        double co=cos(O),so=sin(O),cw=cos(w),sw=sin(w);
        double ex=alpha*(cw*co-sw*so*ci),ey=alpha*(-sw*co-cw*so*ci)*f;
        double nx=alpha*(cw*so+sw*co*ci),ny=alpha*(-sw*so+cw*co*ci)*f;
        double norm=0,prod=0,grp=0,part=0,r0=0,r1=0,r2=0,r3=0,r4=0,r5=0,r6=0;
        const double* d=a;
        for(int i=0;i<n;i++,d+=12) {
            double M=n0*d[0]+M0;
            M-=2*pi*nearbyint(M/(2*pi));
            double E=M+copysign(0.85*ecc,M);
            for(int it=0;it<4;it++){
                double e1=ecc*sin(E),e2=1-ecc*cos(E),q=(E-e1)-M;
                double step=q*e2/(e2*e2-0.5*q*e1);
                E-=step;if(fabs(step)<1.e-11)break;
            }
            double X=cos(E)-ecc,Y=sin(E);
            double v=(ex*d[1]+nx*d[2])*X+(ey*d[1]+ny*d[2])*Y;
            norm+=v*v;prod+=d[3]*v;
            r0+=v*d[4];r1+=v*d[5];r2+=v*d[6];r3+=v*d[7];r4+=v*d[8];r5+=v*d[9];r6+=v*d[10];
            grp+=v;
            if(d[11]!=0.){part+=grp*grp*d[11];grp=0;}
        }
        double rss=base+norm*var-2*prod-part-(r0*r0+r1*r1+r2*r2+r3*r3+r4*r4+r5*r5+r6*r6);
        result[j]=-0.5*(n-7)*log(rss/base);
    }
}
