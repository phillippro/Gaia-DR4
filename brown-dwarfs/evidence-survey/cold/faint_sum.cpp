// Sum continuum-profiled data and template powers at a common grid of
// systemic velocities. Cubic polynomials come from SciPy CubicSpline.
#include <cmath>
#include <algorithm>
extern "C" int project_rvs(int cases,int cols,int visits,int count,int nodes,int split,
         double spacing,double offset,const double* __restrict__ c,
         const double* __restrict__ motion, double* __restrict__ scores) {
    for(int i=0;i<cases;i++) {
        for(int j=0;j<visits;j++) {
            for(int r=0;r<split;r++) {
                double u=motion[(long)i*visits+j]+offset+r*spacing/split;
                int k=(int)std::floor(u/spacing);
                double y=u-k*spacing;
                if(k<0 || k+(nodes-1-r)/split>=count) return i+1;
                for(int d=0;d<cols;d++) {
                    auto x=scores+((long)i*cols+d)*nodes;
                    auto z=c+(((long)d*visits+j)*count+k)*4;
                    for(int p=r;p<nodes;p+=split,z+=4)
                        x[p]+=((z[0]*y+z[1])*y+z[2])*y+z[3];
                }
            }
        }
    }
    return 0;
}
