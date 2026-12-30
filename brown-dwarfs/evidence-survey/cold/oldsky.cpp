// 15-parameter short arc with independent parallax scaling and
// optional effective positions of the inner binary in Tycho.
#include "dynamic.cpp"
extern "C" int oldsky(pairs::Joint *h,int n,int mask,int mean44,const double *par,double *output){
    if(h->law||h->nr||h->ni||h->layout!=15||mask<0||mask>7)return -1;
    std::vector<double> pf;
    for(auto &r:h->obs)pf.push_back(r.pf);
    for(int j=0;j<n;++j,par+=23,output+=5){
        double p[96]={},o[96]={};
        p[0]=p[14]=p[21]=1.;p[4]=par[0];p[5]=par[1];
        if(mask&2)std::copy_n(par+9,7,p+21);
        two::Signal shortA(par+2);
        if(mask&1){
            for(int i=0;i<h->ng;++i){
                auto &r=h->obs[i];if(r.b>.5)continue;
                double s=mean44&&i>=h->ng-h->ntail ?
                    -1.5*shortA.e*(r.e*shortA.E1+r.n*shortA.N1) :
                    shortA.sky(r.t,r.e,r.n);
                r.pf=pf[i]+s;
            }
        }else for(int i=0;i<h->ng;++i)h->obs[i].pf=pf[i];
        if(mask&4){
            two::Signal extra(par+16);
            for(int i=0;i<h->ng;++i){
                auto &r=h->obs[i];
                if(r.b<.5)r.pf+=extra.sky(r.t,r.e,r.n);
            }
        }
        output[0]=ps_eval(h,p,mask&2,o);
        output[1]=o[16];output[2]=o[0];output[3]=o[10];output[4]=o[11];
    }
    for(int i=0;i<h->ng;++i)h->obs[i].pf=pf[i];
    return 0;
}
