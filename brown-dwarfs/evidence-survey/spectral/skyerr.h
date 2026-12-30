// Variable scan precision and imaging scatter. Integrate six linear frame
// parameters and propose five coordinates from a noise-dependent GLS fit.
// The exact likelihood repropagates every accepted wide orbit. No fixed
// posterior estimate of either source's scatter is required.
struct SkyError {
    static constexpr int img=10;
    int n,ng,law,groups;
    int cluster[cap];
    double u[cap][11],var[cap],per[img][img];
    void set(int m,int q,const double* p){
        n=m;ng=q;assert(n-ng==img);law=int(*p++);groups=int(*p++);
        assert(groups<=ng && groups>0);
        for(int i=0;i<ng;i++){
            cluster[i]=int(*p++);var[i]=*p++;
            assert(cluster[i]>=0&&cluster[i]<groups);
        }
        for(int i=0;i<n;i++)for(double &v:u[i])v=*p++;
        for(auto &row:per)for(double &v:row)v=*p++;
        assert(*p==87654.);
    }
};
struct SkyGLS {
    // Work arrays are local to a single likelihood evaluation.
    double iv[cap],sh[cap],C[10][10],L[11][11],pars[6];
    template<int p> static double factor(double (&X)[p][p]){
        double scale=0.;
        for(int i=0;i<p;i++)for(int j=0;j<=i;j++){
            double a=X[i][j];
            for(int k=0;k<j;k++)a-=X[i][k]*X[j][k];
            if(i==j){
                if(!(a>0.))return INVALID;
                scale-=.5*std::log(a);X[i][i]=std::sqrt(a);
            }else X[i][j]=a/X[j][j];
        }
        return scale;
    }
    template<int p> static void forward(const double (&X)[p][p],double *z,int n=p){
        for(int i=0;i<n;i++){
            for(int j=0;j<i;j++)z[i]-=X[i][j]*z[j];
            z[i]/=X[i][i];
        }
    }
    double propose(const SkyError &r,const int *g,const double *noise,const double *res,const double *x,double *theta){
        bool fixed=r.law==0,scale=r.law==3;
        // 0 = original uncertainties; 1 = independent additional noise;
        // 2 = grouped floor; 3 = free source scale in place of CCD errors.
        pars[0]=fixed?.038811744283836054:.002*std::exp(std::log(500.)*noise[0]);
        pars[1]=fixed?2.5925060976461825:.03*std::exp(std::log(400.)*noise[1]);
        pars[2]=fixed?3.:.03*std::exp(std::log(200.)*noise[2]);
        pars[3]=fixed?.1:.03*std::exp(std::log(200.)*noise[3]);
        pars[4]=r.law<2?0.:.95*noise[4];
        pars[5]=r.law<2?0.:.95*noise[5];
        double h=-.5*(r.n-11)*std::log(TWOPI);
        double norm[cap]={},avg[cap][12]={},d[12][12]={};
        for(int i=0;i<r.ng;i++){
            int f=r.cluster[i],b=g[i];
            double jit=sq(pars[b]);
            sh[f]=jit*pars[4+b];
            double v=(fixed||scale?0.:r.var[i])+jit-sh[f];
            double w=iv[i]=1./v;norm[f]+=w;h-=.5*std::log(v);
            const double *a=r.u[i];
            for(int j=0;j<11;j++){
                double vj=w*a[j];
                avg[f][j]+=vj;
                for(int k=0;k<=j;k++)d[j][k]+=vj*a[k];
            }
            avg[f][11]+=w*res[i];
            for(int k=0;k<11;k++)d[11][k]+=w*res[i]*a[k];
        }
        for(int i=0;i<r.groups;i++){
            double w=1.+norm[i]*sh[i];h-=.5*std::log(w);sh[i]/=w;
            if(sh[i])for(int j=0;j<12;j++){
                double vj=sh[i]*avg[i][j];
                for(int k=0;k<=j;k++)d[j][k]-=vj*avg[i][k];
            }
        }
        // Cholesky of the image covariance with common reference terms.
        double s[10][12];
        for(int i=0;i<10;i++){
            for(int j=0;j<=i;j++)C[i][j]=r.per[i][j];
            if(i>=6)C[i][i]+=sq(pars[i<8?2:3]);
            for(int j=0;j<11;j++)s[i][j]=r.u[i+r.ng][j];
            s[i][11]=res[i+r.ng];
        }
        h+=factor(C);
        if(h<-1.e80)return INVALID;
        for(int i=0;i<10;i++)for(int j=0;j<12;j++){
            for(int k=0;k<i;k++)s[i][j]-=C[i][k]*s[k][j];
            s[i][j]/=C[i][i];
            for(int k=0;k<=j;k++)d[j][k]+=s[i][j]*s[i][k];
        }
        for(int j=0;j<11;j++)for(int i=0;i<=j;i++)L[j][i]=d[j][i];
        h+=factor(L);
        if(h<-1.e80)return INVALID;
        forward(L,d[11]);
        for(int i=4;i>=0;i--){
            double e=d[11][6+i]+x[i];
            h+=.5*sq(x[i]);
            for(int j=i+1;j<5;j++)e-=L[j+6][i+6]*theta[j];
            theta[i]=e/L[i+6][i+6];
        }
        return h;
    }
    double residual(const SkyError &r,const double* e)const{
        double tmp[cap]={},p[6]={},v[10];
        for(int i=0;i<r.ng;i++)tmp[r.cluster[i]]+=iv[i]*e[i];
        double z=0.;
        for(int i=0;i<r.ng;i++){
            int j=r.cluster[i];double q=iv[i]*(e[i]-sh[j]*tmp[j]);
            for(int k=0;k<6;k++)p[k]+=q*r.u[i][k];
        }
        // Remove the fitted frame before summing squares. The frame
        // can be orders of magnitude larger than the actual residuals.
        forward(L,p,6);
        for(int i=5;i>=0;i--){
            for(int j=i+1;j<6;j++)p[i]-=L[j][i]*p[j];
            p[i]/=L[i][i];
        }
        for(int i=0;i<r.groups;i++)tmp[i]=0.;
        for(int i=0;i<r.ng;i++){
            double q=e[i];
            for(int j=0;j<6;j++)q-=r.u[i][j]*p[j];
            tmp[r.cluster[i]]+=iv[i]*q;
            z+=iv[i]*q*q;
        }
        for(int j=0;j<r.groups;j++)z-=sh[j]*sq(tmp[j]);
        for(int i=0;i<10;i++)v[i]=e[r.ng+i];
        forward(C,v);
        for(double y:v)z+=sq(y);
        return z;
    }
};
