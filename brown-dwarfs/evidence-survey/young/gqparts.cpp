// Channel diagnostics on the *same physical sky orbit*. Priors and
// determinants cancel under transfer at fixed nuisance parameters.
#include "gq.cpp"
extern "C" void pieces(GLup *g,int n,int d,const char *host,const double *x,const double *a,double *out){
    for(int i=0;i<n;i++){
        const double *t=x+i*d,*s=a+i*5;
        double z[GLup::NN]={},A[GLup::S][GLup::S]={},B[GLup::S][GLup::S]={},C[GLup::S][GLup::S]={},ld=0.,cross=0.;
        const double l=arc(z,g->packed,t,host,nullptr,0);
        assert(l>INVALID);
        g->images(z,s,0,C,ld);g->block(z,s,true,0,A,ld);g->block(z,s,false,0,B,ld);
        for(int j=g->n-g->nt;j<g->n;j++){
            cross+=sq(z[j]-g->Y[j])/g->variance[j];ld+=.5*std::log(g->variance[j]);
        }
        double *r=out+6*i;
        r[0]=C[0][0];r[1]=A[0][0];r[2]=B[0][0];r[3]=cross;r[4]=ld;r[5]=l;
    }
}
