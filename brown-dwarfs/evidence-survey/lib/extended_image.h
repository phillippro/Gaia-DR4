// This path is used only for the extension. The original 6+1 runs have
// independent measurement blocks before the common camera offset. Gl 229
// also has photocentre errors correlated BETWEEN nights and instruments.
std::vector<double> extended_cov;
double dense_image(const double *z,const double *s,double &ld) const {
    const int n=ni*2;
    assert(ni<32 && (int)extended_cov.size()==n*n);
    double L[64*64],y[64],q=0.;ld=0.;
    for(int a=0;a<n;++a){
        const Img &r=im[a/2];
        assert(r.twod);
        double x=z[a]-(a%2 ? r.y:r.x);
        for(int b=0;b<=a;++b){
            double v=extended_cov[n*a+b];
            if(a==b)v+=sq(s[r.cam<ngr?0:1]);
            if((a-b)%2==0 && r.cam==im[b/2].cam)v+=sq(s[r.cam<ngr?4:5]);
            for(int k=0;k<b;++k)v-=L[a*n+k]*L[b*n+k];
            if(a==b){
                assert(v>0.);
                L[a*n+b]=std::sqrt(v);ld+=std::log(v);
            } else {
                L[a*n+b]=v/L[b*n+b];
                x-=y[b]*L[a*n+b];
            }
        }
        y[a]=x/L[a*n+a];q+=sq(y[a]);
    }
    return q;
}
