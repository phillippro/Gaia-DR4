// Batched paired score. Re-use the exact same likelihood implementation.
#include "alternate_profile.cpp"
extern "C" void family_batch(pairfit::Series* s, int n, int d, const double* X, int flag,
       int ngp, int slopes, double width, const double* table, const double* aux,
       double low, double span, double* y){
    assert(slopes==0||slopes==2);
    assert(d==24+slopes+ngp);
    for(int i=0;i<n;++i){
        const double* row=X+i*d;
        double u[42]{},v[42]{},q[2]{};
        for(int j=0;j<d;++j)u[j]=row[j];
        if(slopes==2){q[0]=width*u[d-2];q[1]=width*u[d-1];}
        u[14]=low+span*u[14];
        for(int j=0;j<d-7;++j)v[j]=u[j<11?j:j+7];
        y[2*i]=alt_profile(s,v,0,nullptr,ngp,q,table,aux);
        y[2*i+1]=alt_profile(s,u,flag,nullptr,ngp,q,table,aux);
    }
}
