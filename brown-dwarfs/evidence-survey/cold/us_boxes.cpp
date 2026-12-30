// Binned sliding boxes at variable phase resolution. The raw maximum
// includes sparse candidates. Apply exposure and event count checks
// downstream. Every calibration uses the same trials and normalization.
#include <cmath>
#include <algorithm>
#include <vector>
#include <limits>
extern "C" int uk_boxes(int n, int m, const double* t, const double* wt, const double* flux,
                         int nf, const double* freq,const int* bins, const int* widths,
                         int nm, int keep, double* out) {
    int w0=*std::max_element(bins,bins+nf);
    if(n<50||m<1||nm<1||nf<1||w0>8000||w0<10||keep<1||keep>nf) return 1;
    std::vector<double> W(w0), Y(w0*m), Z(n*m), T(m), A(m), B(m);
    double total=0;
    for(int j=0;j<n;++j) {
        total+=wt[j];
        for(int k=0;k<m;k++) T[k]+=flux[j*m+k]*wt[j];
    }
    if(!(total>0))return 2;
    for(int j=0;j<n;++j) for(int k=0;k<m;k++)
        Z[j*m+k]=(T[k]/total-flux[j*m+k])*wt[j];
    std::fill(out,out+keep*m*5,0.);
    for(int i=0;i<nf;++i) {
        int b=bins[i];double f=freq[i];
        std::fill(W.begin(),W.begin()+b,0.);
        std::fill(Y.begin(),Y.begin()+b*m,0.);
        for(int j=0;j<n;++j) {
            double v=t[j]*f;
            int r=std::min(b-1,int(b*(v-std::floor(v))));
            W[r]+=wt[j];
            for(int k=0;k<m;++k) Y[r*m+k]+=Z[j*m+k];
        }
        int group=(int)((static_cast<long long>(i)*keep)/nf);
        double* save=out+group*m*5;
        for(int l=0;l<nm;++l) {
            int w=widths[l];if(w>=b||w<1)return 3;
            std::fill(A.begin(),A.end(),0.);
            double d=0.;
            for(int r=0;r<w;r++) {
                d+=W[r];
                for(int k=0;k<m;++k) A[k]+=Y[r*m+k];
            }
            for(int r=0;r<b;++r) {
                if(d>=4.5 && d<=.30*total) {
                    double norm=1./std::sqrt(d*(1.-d/total));
                    for(int k=0;k<m;++k) {
                        double score=A[k]*norm;
                        double* p=save+k*5;
                        if(score>p[0]) { p[0]=score;p[1]=i;p[2]=r;p[3]=w;p[4]=A[k]/(d*(1.-d/total)); }
                    }
                }
                int end=r+w;if(end>=b)end-=b;
                d+=W[end]-W[r];
                for(int k=0;k<m;++k) A[k]+=Y[end*m+k]-Y[r*m+k];
            }
        }
    }
    return 0;
}
