/* Probability of two specified row totals for independent categorical trials.
 * Each trial is a period bin with three possible stellar mass classes.
 * This is the same recursion as the Python reference, with the visit axis removed.
 * Compile with cc -std=c99 -O3 -fPIC -shared margin.c -o margin.so
 */
#include <stdlib.h>
#include <string.h>
#include <stddef.h>

int margin_prob(int models, int bins, const double *prob, const int *col,
                int middle, int high, double *result) {
    const int ny=high+1;
    size_t n=(size_t)(middle+1)*ny;
    double *mem=(double *)calloc(2*n, sizeof(double));
    if(!mem) return 1;
    for(int k=0;k<models;++k){
        double *a=mem,*b=mem+n;
        memset(a,0,n*sizeof(double));
        a[0]=1.;
        for(int h=0;h<bins;++h){
            const double *p=prob+k*3*bins+h;
            const double x=p[0], y=p[bins], z=p[2*bins];
            for(int l=0;l<col[h];++l){
                b[0]=x*a[0];
                for(int j=1;j<=high;++j)
                    b[j]=x*a[j]+z*a[j-1];
                for(int i=1;i<=middle;++i){
                    const int j0=i*ny;
                    b[j0]=x*a[j0]+y*a[j0-ny];
                    for(int j=j0+1;j<j0+ny;++j)
                        b[j]=x*a[j]+y*a[j-ny]+z*a[j-1];
                }
                double *tmp=a; a=b; b=tmp;
            }
        }
        result[k]=a[n-1];
    }
    free(mem);
    return 0;
}
