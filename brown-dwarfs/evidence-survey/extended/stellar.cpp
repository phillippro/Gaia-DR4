// Expose the existing full paired score on a packed array of orbital draws.
// Compile as an independent library, preserving the production likelihood.
#define BD_EXTRA_PAIR
#define BD_ANCHOR_PAIR
#include "../paired/model.cpp"
extern "C" void newstar(const pairs::Joint* s,int n,const double* p,int h,double* y){
    for(int j=0;j<n;++j,p+=60+s->nc,y+=11){
        double m[100]{};
        y[0]=ps_eval(s,p,h,m);
        y[1]=m[4]; y[2]=m[5];y[3]=m[50];y[4]=m[51];
        y[5]=m[36];y[6]=m[1];y[7]=m[9];y[8]=m[8];
        y[9]=m[6];y[10]=m[7];
    }
}
