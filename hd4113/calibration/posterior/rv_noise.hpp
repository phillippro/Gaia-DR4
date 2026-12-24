// Exact innovations for the stellar covariance a^2 exp(-|t-t'|/tau).
// All instruments observe a shared process. Whiten the residual and every
// instrument indicator with the same scalar Kalman gain. The normal matrix
// includes the last column for the response, as in the astrometric solve.
struct RVFilter {
    static constexpr int max_n = 12;
    int n;
    double a2, inverse_time, pred_var, last;
    double mean[max_n+1]{}, normal[max_n+1][max_n+1]{};
    bool start = true;
    RVFilter(int n_, double amp, double days):
        n(n_),a2(amp*amp),inverse_time(365.25/days),pred_var(a2),last(0.) {}

    bool add(double t, double data, int channel, double white, double &ld) {
        if (!start && t<last) return false;
        double factor=start ? 0. : exp(-(t-last)*inverse_time);
        pred_var=a2+factor*factor*(pred_var-a2);
        start=false;
        last=t;
        const double v=white+pred_var;
        if (!(v>0.)) return false;
        const double gain=pred_var/v;
        pred_var=white*gain;
        ld+=log(v);
        double innovation[max_n+1];
        for (int k=0;k<=n;k++) {
            const double forecast=factor*mean[k];
            const double x=k==n ? data : double(k==channel);
            const double d=x-forecast;
            mean[k]=forecast+gain*d;
            innovation[k]=d;
            if (d!=0.) {
                const double w=d/v;
                for (int j=0;j<=k;j++) normal[k][j]+=w*innovation[j];
            }
        }
        return true;
    }

    bool finish(double &chi,double &ld,double *out) {
        for (int i=0;i<n;i++) {
            if (!(normal[i][i]>0.)) return false;
            ld+=log(normal[i][i]);
            normal[i][i]=sqrt(normal[i][i]);
            for (int j=i+1;j<=n;j++) normal[j][i]/=normal[i][i];
            for (int j=i+1;j<=n;j++)
                for (int k=i+1;k<=j;k++) normal[j][k]-=normal[j][i]*normal[k][i];
        }
        chi=normal[n][n];
        // Write L^{-1} X^T V^{-1} y followed by its lower triangular L.
        // Conditional offset draws solve L^T beta = rhs + Normal(0,I).
        if (out) {
            for (int i=0;i<n;i++) {
                out[i]=normal[n][i];
                for (int j=0;j<n;j++) out[n+i*n+j]=normal[i][j];
            }
        }
        return true;
    }
};
