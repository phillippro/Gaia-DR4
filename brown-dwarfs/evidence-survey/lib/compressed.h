// Optional canonical-coordinate Gaia compression for the surface build.
// Each row has unit formal variance, with the independent attitude part
// contributing eigenvalue times the sampled block variance.
int ndir=-1;
bool hip=true;
std::vector<double> basis,variance,projected;
void directions(int n,const double *a,const double *v,bool keep){
    assert(n>=0&&n<=ng);
    ndir=n;hip=keep;
    basis.assign(a,a+n*ng);variance.assign(v,v+n);
    projected.assign(n*6,0.);
    for(int i=0;i<n;++i){
        double *u=projected.data()+i*6;
        for(int j=0;j<ng;++j){
            double q=basis[i*ng+j];
            for(int k=0;k<5;++k)u[k]+=q*ast[j].v[k];
            u[5]+=q*ast[j].y;
        }
    }
}
void normal(double S[K][K],const double *z,double g,double &ld)const{
    if(!ndir){
        // Hipparcos does not use the per-source Gaia colour residual.
        // Exclude this inactive column from the flat-prior determinant.
        S[4][4]=1.;
        return;
    }
    for(int i=0;i<ndir;++i){
        double a[K];
        std::copy_n(projected.data()+6*i,5,a);
        double v=-projected[6*i+5];
        const double *p=basis.data()+ng*i;
        for(int j=0;j<ng;++j)v+=p[j]*z[j];
        a[5]=v;
        double f=1.+g*variance[i];
        r1(S,a,1./f);
        ld+=std::log(f);
    }
}
