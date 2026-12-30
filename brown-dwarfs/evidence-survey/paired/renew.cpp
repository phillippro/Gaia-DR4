// Batch the exact scalar likelihood. Preserve the two original builds.
#ifdef RENEW_TREND
#define BD_EXTRA_PAIR
#define BD_ANCHOR_PAIR
#endif
#include "coexisting.cpp"
extern "C" void renew_many(const pairs::Joint* data,int n,int stride,const double* p,
    int host,int bc,double* out,double* meta) {
    for(int i=0;i<n;++i,p+=stride,meta+=12) {
        double o[112]{};
        out[i]=bc ? ps_withc(data,p,host,o) : ps_eval(data,p,host,o);
        int j=0;
        for(int k:{4,5,6,7,36,37,38,39,40,50,51,9})meta[j++]=o[k];
    }
}
