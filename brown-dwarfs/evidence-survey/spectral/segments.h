// GLS for arbitrary time covariance and scalar independent jitter.
// With W the orthonormal rows perpendicular to 1, the flat intercept
// integral gives |C| (1' C^-1 1) = n |W C W'|. Diagonalize W C W'
// once. Every likelihood retains log(n) and all Gaussian determinants.
struct RVControl : public RegularControl {
    double rot[cap][cap],ev[cap];
    void set(int n,int q,const double *p) {
        assert(n>3 && q==n+1);
        for(int i=0;i<n-1;i++) {
            ev[i]=*p++;assert(ev[i]>0.);
            double v=0.,z=0.;
            for(int k=0;k<n;k++){
                rot[i][k]=*p++;v+=rot[i][k];z+=sq(rot[i][k]);
            }
            assert(std::abs(v)<1.e-9 && std::abs(z-1.)<1.e-9);
        }
        assert(*p==8424.);
    }
    double profile(const Measurement*,int n,double j,const double *y,
                   const double *a1=nullptr,const double *a2=nullptr,
                   const double *draw=nullptr,double *g0=nullptr,double *g1=nullptr)const{
        double p=1.,q=0.,r=1.,s=0.,t=0.,ld=std::log(double(n)),chi=0.;
        for(int i=0;i<n-1;i++) {
            double v=ev[i]+sq(j),w=1./v,a=0.,b=0.,e=0.;
            for(int k=0;k<n;k++){
                double d=rot[i][k];e+=d*y[k];
                if(a1){a+=d*a1[k];b+=d*a2[k];}
            }
            chi+=w*e*e;ld+=std::log(v);
            if(a1){p+=w*a*a;q+=w*a*b;r+=w*b*b;s+=w*e*a;t+=w*e*b;}
        }
        if(a1){
            p=std::sqrt(p);q/=p;r=std::sqrt(r-q*q);s/=p;t=(t-q*s)/r;
            ld+=2.*std::log(p*r);
            chi-=s*s+t*t;
            *g1=(t+draw[1])/r;*g0=(s+draw[0]-q*(*g1))/p;
        }
        return -.5*(chi+ld+(n-1)*std::log(TWOPI));
    }
};
