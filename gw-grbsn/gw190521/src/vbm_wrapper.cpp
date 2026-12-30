// Optional batch API to the unmodified VBMicrolensing 5.7 C++ library.
// One instance per process, never used from multiple threads.
#include "VBMicrolensingLibrary.h"
#include <vector>
extern "C" void curves(int n, int m, double tol, double *par, double *t, double *out) {
    static VBMicrolensing v;
    v.Tol=tol;
    v.RelTol=0.1*tol;
    std::vector<double> x(m),y(m);
    for(int j=0;j<n;++j)
        v.BinaryLightCurve(par+7*j,t,out+m*j,x.data(),y.data(),m);
}
