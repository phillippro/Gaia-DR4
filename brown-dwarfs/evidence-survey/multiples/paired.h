// Hierarchical photocentre orbit with paired Gaia visit errors.
// Regressors 0..9 in this local normal matrix have proper N(0,1) priors.
// Eliminating these rank-one calibration terms yields exactly the full
// correlated measurement covariance and its determinant.
inline bool gaia_joint(const double *&data,const double *p,const Orbit& A,const Orbit& B,
                       const double *acc,double &nrm,int &N,Row *normal){
    constexpr int G=32,F=10,S=D+1+F;
    double work[S][S]={};
    for(int i=0;i<F;i++)work[i][i]=1.;
    int clusters=int(*data++);double e=p[4],rt=std::sqrt(1.-e*e);
    const double corrE=p[12],corrJ=p[15];
    for(int c=0;c<clusters;c++){
        const int n=int(*data++);if(n<1||n>G)return false;
        N+=n;double L[G][G],X[G][S]={};
        for(int i=0;i<n;i++){
            const double *v=data+20*i;
            const int k=int(v[0]);double t=v[1],u=v[2],b=v[3],se=v[4];
            if(k<0||k>1)return false;
            for(int j=0;j<=i;j++){
                const double *w=data+20*j;
                int o=int(w[0]);double var;
                if(i==j)var=se*se+p[k]*p[k];
                else if(k==o)var=.30*p[k]*p[k];
                else {
                    bool matched=(std::abs(t-w[1])<5./86400.);
                    var=.30*corrJ*p[k]*p[o];
                    if(matched)var+=.7*corrJ*p[k]*p[o]+corrE*se*w[4];
                }
                for(int r=0;r<j;r++)var-=L[i][r]*L[j][r];
                if(i!=j)L[i][j]=var/L[j][j];
                else{
                    if(!(var>0.))return false;
                    nrm+=std::log(var);L[i][i]=std::sqrt(var);
                }
            }
            auto x=X[i];
            for(int l=0;l<5;l++){
                x[k*5+l]=v[13+l];x[F+k*5+l]=v[8+l];
            }
            if(k==0){
                double co,si;kepler(tau*(t-p[3])/p[2],e,co,si);
                x[F+10]=u*(co-e);x[F+11]=u*si*rt;
                x[F+12]=b*(co-e);x[F+13]=b*si*rt;
            }
            x[F+14]=v[7]+(k==0?A:B).along(t,u,b);
            x[F+15]=v[5]-acc[k]*v[6];
            for(int j=0;j<i;j++)for(int l=0;l<S;l++)x[l]-=L[i][j]*X[j][l];
            double iv=1./L[i][i];
            for(int l=0;l<S;l++)x[l]*=iv;
            for(int j=0;j<S;j++)if(x[j]!=0.)for(int l=j;l<S;l++)work[j][l]+=x[j]*x[l];
        }
        data+=n*20;
    }
    for(int j=0;j<F;j++){
        const double v=work[j][j];if(!(v>0.))return false;
        nrm+=std::log(v);double f=1./std::sqrt(v);
        for(int l=j+1;l<S;l++)work[j][l]*=f;
        for(int i=j+1;i<S;i++)for(int l=i;l<S;l++)work[i][l]-=work[j][i]*work[j][l];
    }
    for(int i=0;i<=D;i++)for(int l=i;l<=D;l++)normal[i][l]=work[i+F][l+F];
    return true;
}
