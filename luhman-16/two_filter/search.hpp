#pragma once
#include "joint.hpp"
#include "../refit/scan.hpp"

namespace dual {
// Reuse the original two-host 10–400 day grid. Both HST filters now
// contribute nonzero templates in one covariance block, so X'WX must
// include the off-diagonal precision term as well as both diagonals.
template<int B>
void screen(const Model &d,const l16::Bank &bank,const Work &w,double *scores) {
    Matrix L;
    Vec r;
    l16::normal(d.all,w,B,L,r);
    if(!L.factor(B)) throw std::runtime_error("singular orbit screen");
    L.forward(r.data(),B);
    alignas(64) double Y[MAX_N][B+1];
    for(int h=0;h<2;++h) {
        for (int i:bank.use[h]) {
            const int j=d.all.rows[i].peer;
            double sign=i>=d.ng && !h?-1.:1.;
            for(int a=0;a<B;++a) Y[i][a]=sign*(w.diag[i]*w.J[i][a]+w.off[i]*w.J[j][a]);
            Y[i][B]=sign*(w.diag[i]*w.residual[i]+w.off[i]*w.residual[j]);
        }
        for(int k=0;k<bank.size;++k) {
            const auto &x=bank.waves[k];
            alignas(64) double t[4][B+1]={};
            double gram[4][4]={};
            for (int i:bank.use[h]) {
                for (int a=0;a<4;++a) {
                    const double s=x[i][a];
                    for(int m=0;m<=B;++m) t[a][m]+=s*Y[i][m];
                    double p=w.diag[i]*s;
                    if(i>=d.ng) p+=w.off[i]*x[d.all.rows[i].peer][a];
                    for(int b=0;b<=a;++b) gram[a][b]+=p*x[i][b];
                }
            }
            Matrix G;
            double z[4];
            for(int a=0;a<4;++a) {
                L.forward(t[a],B);
                z[a]=t[a][B];
                for(int m=0;m<B;++m) z[a]-=t[a][m]*r[m];
                for(int b=0;b<=a;++b) {
                    double g=gram[a][b];
                    for(int m=0;m<B;++m) g-=t[a][m]*t[b][m];
                    G.a[a][b]=g;
                }
            }
            if(!G.factor(4)) throw std::runtime_error("singular screen");
            G.forward(z,4);
            scores[h*bank.size+k]=z[0]*z[0]+z[1]*z[1]+z[2]*z[2]+z[3]*z[3];
        }
    }
}

inline std::vector<l16::Candidate> maxima(const l16::Bank &bank,const double *score,int h) {
    std::vector<l16::Candidate> choices;
    const double *s=score+h*bank.size;
    for(int k=0;k<bank.size;++k) {
        if((k && s[k]<s[k-1]) || (k+1<bank.size && s[k]<=s[k+1])) continue;
        double dx=0., sc=s[k];
        if(k>0 && k+1<bank.size) {
            double a=s[k]-s[k-1],b=s[k]-s[k+1];
            dx=.5*(a-b)/(a+b);
            sc+=.25*(a-b)*dx;
        }
        choices.push_back({h,k,bank.f0+(k+dx)*bank.step,sc});
    }
    std::sort(choices.begin(),choices.end(),[](const auto &a,const auto &b){return a.score>b.score;});
    return choices;
}
} // namespace dual
