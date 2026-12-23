// Fast screening of both hosts using the *current realisation's* refitted
// null. Only the full nonlinear, normalised likelihood is used for detection.
#pragma once
#include "core.hpp"

namespace l16 {
struct Candidate { int h, k; double freq, score; };
struct Bank {
    const Data &data;
    int size;
    double span, step;
    static constexpr double f0=1./400.;
    std::vector<Wave> waves;
    std::vector<int> use[2];
    explicit Bank(const Data &d, int over):data(d) {
        double low=d.rows[0].t, high=low;
        for (int i=0; i<d.n; ++i) {
            low=std::min(low,d.rows[i].t);
            high=std::max(high,d.rows[i].t);
            for (int h=0; h<2; ++h)
                if (d.rows[i].h==h || d.rows[i].h==2) use[h].push_back(i);
        }
        span=365.25*(high-low);
        size=1+int(std::ceil(over*span*(.1-f0)));
        step=(.1-f0)/(size-1);
        waves.resize(size);
        for (int k=0; k<size; ++k) {
            for (int i=0; i<d.n; ++i) {
                const auto &r=d.rows[i];
                double a=TAU*365.25*r.t*(f0+k*step);
                double c=std::cos(a), s=std::sin(a);
                waves[k][i]={r.u*c,r.u*s,r.v*c,r.v*s};
            }
        }
    }

    // Compute the Schur complement of J' W J. A template has at most
    // one nonzero Gaia row per block, so X' W X only needs the diagonal.
    template<int B>
    void scores(const Work &w, double *out) const {
        Matrix L;
        Vec r;
        normal(data,w,B,L,r);
        if (!L.factor(B)) throw std::runtime_error("singular screening orbit");
        L.forward(r.data(),B);
        alignas(64) double Y[MAX_N][B+1];
        for (int h=0; h<2; ++h) {
            for (int i:use[h]) {
                int j=data.rows[i].peer;
                double sign=data.rows[i].h==2 && h==0 ? -1.:1.;
                for (int a=0; a<B; ++a)
                    Y[i][a]=sign*(w.diag[i]*w.J[i][a]+w.off[i]*w.J[j][a]);
                Y[i][B]=sign*(w.diag[i]*w.residual[i]+w.off[i]*w.residual[j]);
            }
            for (int k=0; k<size; ++k) {
                const Wave &X=waves[k];
                alignas(64) double t[4][B+1]={};
                double gram[4][4]={};
                for (int i:use[h]) {
                    for (int a=0; a<4; ++a) {
                        double x=X[i][a];
                        for (int m=0; m<=B; ++m) t[a][m]+=x*Y[i][m];
                        for (int b=0; b<=a; ++b) gram[a][b]+=x*w.diag[i]*X[i][b];
                    }
                }
                Matrix G;
                double z[4];
                for (int a=0; a<4; ++a) {
                    L.forward(t[a],B);
                    z[a]=t[a][B];
                    for (int m=0; m<B; ++m) z[a]-=t[a][m]*r[m];
                    for (int b=0; b<=a; ++b) {
                        double g=gram[a][b];
                        for (int m=0; m<B; ++m) g-=t[a][m]*t[b][m];
                        G.a[a][b]=g;
                    }
                }
                if (!G.factor(4)) throw std::runtime_error("singular screening signal");
                G.forward(z,4);
                out[h*size+k]=z[0]*z[0]+z[1]*z[1]+z[2]*z[2]+z[3]*z[3];
            }
        }
    }

    std::vector<Candidate> peaks(const Work &w, int keep, double *all=nullptr) const {
        std::vector<double> score(2*size);
        if (data.base==13) scores<13>(w,score.data());
        else if (data.base==15) scores<15>(w,score.data());
        else scores<17>(w,score.data());
        if (all) std::copy(score.begin(),score.end(),all);
        std::vector<Candidate> out;
        for (int h=0; h<2; ++h) {
            std::vector<Candidate> choices;
            const double *s=score.data()+h*size;
            for (int k=0; k<size; ++k) {
                if ((k>0 && s[k]<s[k-1]) || (k<size-1 && s[k]<=s[k+1])) continue;
                double dx=0., sc=s[k];
                if (k>0 && k<size-1) {
                    double a=s[k]-s[k-1], b=s[k]-s[k+1];
                    dx=.5*(a-b)/(a+b);
                    sc+=.25*(a-b)*dx;
                }
                choices.push_back(Candidate{h,k,f0+(k+dx)*step,sc});
            }
            std::sort(choices.begin(),choices.end(),[](const Candidate &a,const Candidate &b) {
                return a.score>b.score;
            });
            if (int(choices.size())>keep) choices.resize(keep);
            out.insert(out.end(),choices.begin(),choices.end());
        }
        return out;
    }
};

// Warm start from the nested null. A slow mixture fixed point gets a
// longer run. Each candidate goes through its own unconstrained refit
// of the sky, orbit, extra variances, outlier responsibilities and signal.
inline State checked(const Data &d, State s, const double *y, const Wave *wave,
                     Work &w, int &slow) {
    State r=fit(d,s,y,wave,w);
    if (r.status) {
        ++slow;
        int it=r.iterations;
        r=fit(d,r,y,wave,w,40000);
        r.iterations+=it;
    }
    if (r.status) throw std::runtime_error("unconverged fit");
    return r;
}
}  // namespace l16
