// Optional secondary and alternate physical priors. Compatible allocation
// and lifecycle with pair_fit.cpp. Only the trial parameter vector grows.
#define CD_ALTERNATES
#include "pair_fit.cpp"
extern "C" double alt_profile(pairfit::Series* s,const double* u,int model,double* out,
                              int ngp,const double* b,const double* tab,const double* cfg){
    int n=s->nb;
    double p[42]{};
    const int k=17+7*int(bool(model&1))+7*int(bool(model&2));
    for(int i=0;i<k;++i)p[i]=u[i];
    p[k]=ngp?u[k]:-210.;p[k+1]=ngp?u[k+1]:.5;p[k+2]=ngp==3?u[k+2]:.5;
    for(int i=0;i<5;i++)p[35+i]=cfg[i];
    const double a=b[0],c=b[1];
    for(int i=0;i<n;++i){
        s->b[i].x=tab[0]+tab[1]*a+tab[2]*c;tab+=3;
    }
    for(int i=0;i<n;++i)for(int j=0;j<n;++j){
        s->extra.V[i][j]=tab[0]+a*(tab[1]+a*tab[3]+c*tab[4])+c*(tab[2]+c*tab[5]);
        tab+=6;
    }
    assert(*tab==62426.);
    return s->eval(p,model,out);
}
