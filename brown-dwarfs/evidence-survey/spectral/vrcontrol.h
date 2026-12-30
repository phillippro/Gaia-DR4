// Integrate the shared RV zero point, standard-normal nuisance amplitudes
// and (optionally) the two orbit coefficients. Put these two columns last
// for a conditional draw from the lower right Cholesky block. Equivalent to
// forming the full positive definite time covariance and projecting out 1.
struct RVControl {
    static constexpr int nc=12;
    int nvec=0;
    double A[cap][nc];
    void set(int n,int q,const double *x){
        assert(q>=0&&q<=nc-2);
        nvec=q;
        for(int i=0;i<n;i++)for(int j=0;j<q;j++)A[i][j]=*x++;
    }
    double profile(const Measurement *b,int n,double j,const double *y,
                   const double *a1=nullptr,const double *a2=nullptr,
                   const double *draw=nullptr,double *g0=nullptr,double *g1=nullptr)const{
        int m=nvec+(a1?2:0);
        double L[nc][nc]={},s[nc]={},z[nc]={},sum=0.,sy=0.,det=0.,chi=0.;
        double w[cap];
        auto dx=[&](int i,int k){return k<nvec?A[i][k]:(k==nvec?a1[i]:a2[i]);};
        for(int i=0;i<n;i++){
            double v=sq(b[i].s)+sq(j);
            w[i]=1./v;sum+=w[i];sy+=w[i]*y[i];det+=std::log(v);
            for(int k=0;k<m;k++)s[k]+=w[i]*dx(i,k);
        }
        det+=std::log(sum);sy/=sum;
        for(int k=0;k<m;k++){s[k]/=sum;L[k][k]=1.;}
        for(int i=0;i<n;i++){
            double r=y[i]-sy,t[nc];
            chi+=r*r*w[i];
            for(int k=0;k<m;k++){
                t[k]=dx(i,k)-s[k];double wx=t[k]*w[i];
                z[k]+=wx*r;
                for(int l=0;l<=k;l++)L[k][l]+=wx*t[l];
            }
        }
        for(int k=0;k<m;k++){
            for(int l=0;l<=k;l++){
                double v=L[k][l];
                for(int h=0;h<l;h++)v-=L[k][h]*L[l][h];
                if(k!=l){
                    L[k][l]=v/L[l][l];z[k]-=L[k][l]*z[l];
                }else{
                    L[k][k]=std::sqrt(v);det+=std::log(v);
                    z[k]/=L[k][k];chi-=sq(z[k]);
                }
            }
        }
        if(a1){
            *g1=(z[m-1]+draw[1])/L[m-1][m-1];
            *g0=(z[m-2]+draw[0]-L[m-1][m-2]*(*g1))/L[m-2][m-2];
        }
        return -.5*(chi+det+(n-1)*std::log(TWOPI));
    }
    static double period(double u,int opt,double &jac){
        if(opt&32)return 365.25/2.;
        if((opt&16)&&(opt&4))return 10.*std::exp(u*std::log(80.));
        if(!(opt&4))return 150.*std::exp(u*std::log(200./150.));
        // This CDF is an importance proposal over ALL of 10--800 days.
        // The density correction restores the uniform prior in log period.
        constexpr double edges[]={10.,104.,123.,150.,164.,178.,194.,270.,380.,800.};
        constexpr double frac[]={0.,.15,.225,.26,.31,.80,.86,.895,.96,1.};
        int k=0;while(k<8&&u>frac[k+1])k++;
        double slope=std::log(edges[k+1]/edges[k])/(frac[k+1]-frac[k]);
        jac+=std::log(slope/std::log(80.));
        return edges[k]*std::exp((u-frac[k])*slope);
    }
};
