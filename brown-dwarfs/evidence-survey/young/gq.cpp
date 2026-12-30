// Conditional cube for GQ Lup. Direct Keplerian sky/RV likelihood at
// every point. The local series is only a proposal and is always divided
// out, with a normalized heavy-tailed change of variables. A separate
// vectorized Python implementation uses dense Cholesky and QR.
#include "arc.cpp"
namespace {
struct GLup{
    static constexpr int NN=170,B=26,S=13;
    double packed[6+6*NN],Y[NN],T[NN][5],H[NN][10],C[B][B],variance[NN];
    int n,ni,nh,ng,nr,nt,dim,noise[NN],ngh,nrh;
    std::vector<std::vector<int>> astro,rv;
    GLup(const double *a){
        n=int(*a++);ni=int(*a++);ng=int(*a++);nr=int(*a++);nt=int(*a++);dim=int(*a++);
        ngh=int(*a++);nrh=int(*a++);
        assert(n<=NN && ni<=B && ni+ng+nr+nt==n && ngh<=5 && nrh<=10 && (dim==4||dim==5));
        for(int i=0;i<6+6*n;i++)packed[i]=*a++;
        assert(int(packed[0])==n);
        for(int i=0;i<n;i++){
            Y[i]=*a++;variance[i]=*a++;noise[i]=int(*a++);
            for(int j=0;j<5;j++)T[i][j]=*a++;
            for(int j=0;j<10;j++)H[i][j]=*a++;
            if(i>=ni&&i<ni+ng){
                while(int(astro.size())<=noise[i])astro.emplace_back();
                astro[noise[i]].push_back(i);
            }else if(i>=ni+ng&&i<ni+ng+nr){
                while(int(rv.size())<=noise[i])rv.emplace_back();
                rv[noise[i]].push_back(i);
            }
        }
        for(int i=0;i<ni;i++)for(int j=0;j<ni;j++)C[i][j]=*a++;
        assert(*a==4718.);
    }
    void images(const double *obs,const double *noise0,int d,double G[S][S],double &ld)const{
        double L[B][B],U[B][6];
        for(int i=0;i<ni;i++){
            for(int j=0;j<=i;j++){
                double t=C[i][j]+(i==j?sq(noise0[noise[i]]):0.);
                for(int k=0;k<j;k++)t-=L[i][k]*L[j][k];
                L[i][j]=(i==j?std::sqrt(t):t/L[j][j]);
            }
            ld+=std::log(L[i][i]);
            for(int j=0;j<=d;j++){
                double t=j==d?obs[i]-Y[i]:T[i][j];
                for(int k=0;k<i;k++)t-=L[i][k]*U[k][j];
                U[i][j]=t/L[i][i];
                for(int k=0;k<=j;k++)G[j][k]+=U[i][j]*U[i][k];
            }
        }
    }
    void block(const double *obs,const double *noise0,bool ga,int d,double G[S][S],double &ld)const{
        const auto &set=ga?astro:rv;
        if(set.empty())return;
        double E[S][S]={};
        const int nh=ga?ngh:nrh,count=nh+d+1;
        const double common=sq(noise0[ga?2:3]),white=(ga?sq(noise0[4]):0.);
        for(const auto &seq:set){
            double u[S]={},sum=0.;
            for(int i:seq){
                double weight=1./(variance[i]+white),v[S];
                ld-=.5*std::log(weight);sum+=weight;
                for(int j=0;j<nh;j++)v[j]=H[i][j];
                for(int j=0;j<d;j++)v[nh+j]=T[i][j];
                v[nh+d]=obs[i]-Y[i];
                for(int j=0;j<count;j++){
                    const double q=weight*v[j];u[j]+=q;
                    for(int k=0;k<=j;k++)E[j][k]+=q*v[k];
                }
            }
            const double h=common/(1.+sum*common);
            ld+=.5*std::log1p(sum*common);
            for(int j=0;j<count;j++)for(int k=0;k<=j;k++)E[j][k]-=h*u[j]*u[k];
        }
        for(int i=0;i<nh;i++){
            ld+=.5*std::log(E[i][i]);
            for(int j=i+1;j<count;j++){
                double u=E[j][i]/E[i][i];
                for(int k=i+1;k<=j;k++)E[j][k]-=u*E[k][i];
            }
        }
        for(int i=0;i<=d;i++)for(int j=0;j<=i;j++)G[i][j]+=E[nh+i][nh+j];
    }
    double evaluate(double *x,const double *sc,const double *u,const char *host,double *meta,double *debug)const{
        double z[NN]={},G[S][S]={},ls=0.;
        const int coord[5]={0,1,2,3,8};
        arc(z,packed,x,host,nullptr,1);
        images(z,sc,dim,G,ls);
        block(z,sc,true,dim,G,ls);
        double jac=0.,c[5]={},L[5][5]={};
        // Reverse Cholesky of the projected normal matrix gives a lower
        // triangular factor of its inverse. x=mu+L^{-1}t.
        for(int i=dim-1;i>=0;i--){
            double b=-G[dim][i];
            for(int j=i;j>=0;j--){
                double a=G[i][j]+(i==j?1.e-10:0.);
                for(int k=i+1;k<dim;k++)a-=L[k][i]*L[k][j];
                L[i][j]=(i==j?std::sqrt(a):a/L[i][i]);
            }
            for(int k=i+1;k<dim;k++)b-=L[k][i]*c[k];
            c[i]=b/L[i][i];
        }
        double v[5]={};
        for(int i=0;i<dim;i++){
            double r=2.*u[i]-1.,s=(1.-r)*(1.+r);
            if(!(s>0.))return INVALID;
            double t=c[i]+r/std::sqrt(s);
            for(int j=0;j<i;j++)t-=L[i][j]*v[j];
            v[i]=t/L[i][i];
            x[coord[i]]+=v[i];
            jac+=std::log(2./L[i][i])-1.5*std::log(s);
        }
        double prior=arc(z,packed,x,host,meta,0);
        if(prior<=INVALID)return INVALID;
        double E[S][S]={},ld=0.;
        images(z,sc,0,E,ld);
        block(z,sc,true,0,E,ld);
        block(z,sc,false,0,E,ld);
        for(int i=n-nt;i<n;i++){
            E[0][0]+=sq(z[i]-Y[i])/variance[i];ld+=.5*std::log(variance[i]);
        }
        const double score=prior+jac-ld-.5*E[0][0];
        debug[0]=prior;debug[1]=jac;debug[2]=ld;debug[3]=E[0][0];
        return std::isfinite(score)?score:INVALID;
    }
};
}
extern "C" void *newgq(const double *a){return new GLup(a);}
extern "C" void freegq(GLup *g){delete g;}
extern "C" void seriesgq(GLup *g,int n,int d,const char *host,double *x,const double *a,const double *u,double *meta,double *z,double *dbg){
    for(int i=0;i<n;i++)z[i]=g->evaluate(x+i*d,a+5*i,u+5*i,host,meta+8*i,dbg+4*i);
}

