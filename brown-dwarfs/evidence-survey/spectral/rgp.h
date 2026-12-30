// Optional correlated residuals on the velocities of B.
// The same proper priors apply under all four physical hypotheses.
// Whiten all epochs and both Kepler columns once per noise draw.
struct RVControl : public RegularControl {
    static constexpr int lim=28;
    double V[lim][lim],delta[lim][lim];
    int kind;
    void set(int n,int q,const double *p) {
        if(q!=-1)return; // initialization is supplied by GP after the sky frame
        assert(n<=lim && int(*p++)==n);
        kind=int(*p++);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)V[i][j]=*p++;
        const double *t=p,*b=p+n;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++) {
            delta[i][j]=std::abs(t[i]-t[j]);
            if(kind==1)delta[i][j]=std::abs(b[i]-b[j]);
            if(kind==2)delta[i][j]=365.25/(TWOPI*.5)*std::abs(std::sin((TWOPI*.5)*(t[i]-t[j])/365.25));
        }
        assert(p[2*n]==32322.);
    }
    struct White {
        double L[lim][lim],unit[lim],sum,logdet;
        double pars[3];
        White(const RVControl &b,int n,const double *u,double jitter) {
            const double scale=pars[0]=10.*std::exp(u[0]*std::log(50.));
            const int k=b.kind;
            double width;
            if(k==1)width=.5*std::exp(u[1]*std::log(40.));
            else if(k==2)width=3.*std::exp(u[1]*std::log(60.));
            else if(k==3)width=10.*std::exp(u[1]*std::log(80.));
            else width=3.*std::exp(u[1]*std::log(365./3.));
            pars[1]=width;
            const double cycles=pars[2]=k==3?.3*std::exp(u[2]*std::log(10./.3)):0.;
            logdet=sum=0.;
            for(int i=0;i<n;i++){
                double z=1.;
                for(int j=0;j<=i;j++){
                    const double a=b.delta[i][j]/width;
                    double f;
                    if(k==1 || k==2)f=std::exp(-.5*a*a);
                    else if(k==3)f=std::exp(-a/cycles)*std::cos(TWOPI*a);
                    else f=(1.+std::sqrt(3.)*a)*std::exp(-std::sqrt(3.)*a);
                    double v=b.V[i][j]+f*scale*scale;
                    for(int h=0;h<j;h++)v-=L[i][h]*L[j][h];
                    if(i==j){
                        v+=sq(jitter);assert(v>0.);
                        L[i][i]=std::sqrt(v);logdet+=std::log(v);
                    }else{
                        L[i][j]=v/L[j][j];z-=L[i][j]*unit[j];
                    }
                }
                unit[i]=z/L[i][i];sum+=sq(unit[i]);
            }
            logdet+=std::log(sum);
        }
        void remove(int n,const double *x,double *z)const{
            double c=0.;
            for(int i=0;i<n;i++){
                double v=x[i]-x[0];
                for(int j=0;j<i;j++)v-=L[i][j]*z[j];
                z[i]=v/L[i][i];c+=unit[i]*z[i];
            }
            c/=sum;
            for(int i=0;i<n;i++)z[i]-=unit[i]*c;
        }
        double profile(const Measurement*,int n,double,const double *y,
                       const double *a1=nullptr,const double *a2=nullptr,
                       const double *draw=nullptr,double *g0=nullptr,double *g1=nullptr)const {
            double x[lim],a[lim],b[lim],ld=logdet,chi=0.;
            remove(n,y,x);
            for(int i=0;i<n;i++)chi+=sq(x[i]);
            if(a1){
                remove(n,a1,a);remove(n,a2,b);
                double p=1.,q=0.,r=1.,s=0.,t=0.;
                for(int i=0;i<n;i++){
                    p+=sq(a[i]);q+=a[i]*b[i];r+=sq(b[i]);s+=a[i]*x[i];t+=b[i]*x[i];
                }
                p=std::sqrt(p);q/=p;r=std::sqrt(r-q*q);s/=p;t=(t-q*s)/r;
                ld+=2.*std::log(p*r);
                chi-=s*s+t*t;
                *g1=(t+draw[1])/r;*g0=(s+draw[0]-q*(*g1))/p;
            }
            return -.5*(chi+ld+(n-1)*std::log(TWOPI));
        }
    };
};
