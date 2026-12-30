// Integrate a common velocity offset and a discrete width in each spectrum fit.
// A shift changes only the fractional coordinate of a translated spline,
// not the uniform spacing of the offset grid. Bounds use the convex hull
// of the four Bernstein control points per interval. Entire grid panels
// far below the largest evaluated term may therefore be skipped safely.
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
extern "C" int curve_total(int N,int H,int M,int V,int G,double x0,double dx,
                          const double *c,const double *b,const double *r,
                          double* answer, double* edge,double* counts){
    const int L=12;
    if(!N||!H||!M||!V||!G||G%L) return -1;
    const int W=G/L;
    std::vector<int> index(M),ix(M);
    std::vector<double> frac(M),upper(H*W),sums(H*G);
    long long active=0;
    const double lowest=-std::numeric_limits<double>::infinity();
    for(int n=0;n<N;++n){
        for(int i=0;i<M;++i){
            const double z=x0+dx*r[n*M+i];
            if(!std::isfinite(z)||z<0||z+G>V)return 1;
            const int j=(int)std::floor(z);
            index[i]=i*V+j;
            frac[i]=z-j;
        }
        std::fill(upper.begin(),upper.end(),0.);
        for(int h=0;h<H;++h){
            double *q=upper.data()+h*W;
            for(int i=0;i<M;++i){
                const double* t=b+h*M*V+index[i];
                for(int k=0;k<W;++k)q[k]+=t[k*L];
            }
        }
        const int lead=std::max_element(upper.begin(),upper.end())-upper.begin();
        double best=lowest;
        auto measure=[&](int u){
            int h=u/W;
            int w=u%W;
            double* q=sums.data()+u*L;
            std::fill(q,q+L,0.);
            for(int i=0;i<M;++i){
                int j=h*M*V+index[i]+w*L;
                const double f=frac[i];
                const double* d=c+j;
                const double* g=d+H*M*V;
                const double* a=g+H*M*V;
                const double* e=a+H*M*V;
                for(int k=0;k<L;++k)q[k]+=((e[k]*f+a[k])*f+g[k])*f+d[k];
            }
            ++active;
            double mx=*std::max_element(q,q+L);
            if(mx>upper[u]+1.e-6)return false;
            best=std::max(best,mx);
            return true;
        };
        if(!measure(lead))return 2;
        for(int k=0;k<H*W;++k){
            if(k==lead)continue;
            if(upper[k]<best-44.)std::fill(sums.data()+k*L,sums.data()+k*L+L,lowest);
            else if(!measure(k))return 3;
        }
        double total=0.,tail=0.;
        for(int h=0;h<H;++h){
            for(int j=0;j<G;++j){
                double v=sums[h*G+j]-best;
                if(v< -44.) continue;
                double y=std::exp(v);
                if(j<4||j>=G-4)tail+=y;
                total+=y;
            }
        }
        if(!(total>0.)||!std::isfinite(best))return 4;
        answer[n]=best+std::log(total/(H*G));edge[n]=tail/total;
    }
    counts[0]=double(active)/(N*H*W);
    return 0;
}
