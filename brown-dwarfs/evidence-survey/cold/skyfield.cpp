// Joint measurement of two resolved photocentres, optionally carrying
// two independent terms on A and one on B. Inputs have units AU, TCB
// days and radians. Same perspective term and parallax integration for
// all three signals. No RV samples are used by this likelihood.
#include "dynamic.cpp"
extern "C" int skyfield(pairs::Joint *h,int n,int mask,const double *par,double *output) {
    if(h->law||h->nr||h->ni||h->layout!=15||mask<0||mask>7)return -1;
    std::vector<double> pf;
    for(auto &r:h->obs)pf.push_back(r.pf);
    for(int j=0;j<n;++j,par+=23,output+=5) {
        double p[96]={},o[96]={};
        p[0]=1.;p[4]=par[0];p[5]=par[1];
        p[14]=1.;p[21]=1.;
        if(mask&1) std::copy_n(par+2,7,p+14);
        if(mask&2) std::copy_n(par+9,7,p+21);
        if(mask&4){
            two::Signal extra(par+16);
            for(int i=0;i<h->ng;++i){
                auto &r=h->obs[i];
                if(r.b<.5)r.pf=pf[i]+extra.sky(r.t,r.e,r.n);
            }
        }
        output[0]=ps_eval(h,p,mask&3,o);
        output[1]=o[16];output[2]=o[0];output[3]=o[10];output[4]=o[11];
    }
    if(mask&4)for(int i=0;i<h->ng;++i)h->obs[i].pf=pf[i];
    return 0;
}
