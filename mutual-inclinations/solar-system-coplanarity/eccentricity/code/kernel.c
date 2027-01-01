/* Cubic interpolation for the observed-sample orbit likelihood.
   Coordinates use a regular predictor grid and regular log angular scale.
   The four input images (or two) are conditional states of a single draw. */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static inline int cubic(double z,int n,double w[4]){
    int i=(int)floor(z)-1;
    if(i<0)i=0;
    if(i>n-4)i=n-4;
    double v=z-i;
    w[0]=-(v-1)*(v-2)*(v-3)/6.;
    w[1]=v*(v-2)*(v-3)/2.;
    w[2]=-v*(v-1)*(v-3)/2.;
    w[3]=v*(v-1)*(v-2)/6.;
    return i;
}

/* x and y here are mesh positions, not physical units.
   ef[n,nb] includes the prior ratio for each eccentricity law.
   mass[n,nim] includes inverse interim angular density and draw count. */
int bin2(int n,int nim,int nb,int nx,int ny,
         const double *x,const double *y,const double *ef,
         const double *mass,double *restrict out){
    for(int i=0;i<n;i++){
        if(x[i]<0 || x[i]>nx-1+1e-10)return 1;
        double a[4];int jx=cubic(x[i],nx,a);
        for(int k=i*nim;k<i*nim+nim;k++){
            if(mass[k]==0.)continue;
            if(y[k]<0 || y[k]>ny-1+1e-10)return 2;
            double b[4];int jy=cubic(y[k],ny,b);
            for(int h=0;h<nb;h++){
                double m=mass[k]*ef[i*nb+h];
                if(m==0.)continue;
                for(int j=0;j<4;j++){
                    double *dst=out+(h*nx+jx+j)*ny+jy;
                    double w=m*a[j];
                    for(int l=0;l<4;l++)dst[l]+=w*b[l];
                }
            }
        }
    }
    return 0;
}

static inline void add(int n,const double *restrict src,double c,double *restrict dst){
    for(int h=0;h<n;h++)dst[h]+=c*src[h];
}

/* table axes (ns,nx,nb,nh). A class-specific selection ratio optionally
   adds (r-1) times the integral inside the broad cut. Coefficients are
   computed in Python and include the normalization conditional on x.
   law=0 uses one scale varying in x. law=1 mixes two constant scales. */
int evaluate(int rows,int nh,int nb,int nx,int ns,int law,int sel,
             const double *restrict all,const double *restrict inside,
             const double *restrict ecc,const double *restrict scales,
             const double *restrict mix,const double *restrict ratio,
             double *restrict result){
    const int nc=law?2:1;
    const int stride=nh*nb*nx;
    for(int i=0;i<rows;i++){
        double *dst=result+nh*i;
        memset(dst,0,nh*sizeof(double));
        for(int k=0;k<nc;k++){
            double a[4];int r=0;
            if(law)r=cubic(scales[i*2+k]*(ns-1.),ns,a);
            for(int j=0;j<nx;j++){
                int index=i*nx+j;
                if(!law)r=cubic(scales[index]*(ns-1.),ns,a);
                const double w=mix[index*nc+k];
                const double m=ratio[j];
                for(int l=0;l<4;l++){
                    const double v=w*a[l];
                    if(v==0.)continue;
                    int off=(r+l)*stride+j*nb*nh;
                    for(int b=0;b<nb;b++){
                        const double u=v*ecc[i*nb+b];
                        add(nh,all+off+b*nh,u,dst);
                        if(sel)add(nh,inside+off+b*nh,u*m,dst);
                    }
                }
            }
        }
    }
    return 0;
}
