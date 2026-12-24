// Hexadecapole (l=4) potential from averaging r^4 P4(rhat dot Rhat) / R^5.
// Inputs are scalar invariants (e^2, f^2, e.n, j.n, e.f, j.f).
// Differentiate through the scalar moments with forward-mode derivatives.
struct Dual {
    double v,g[6];
    Dual(double a=0,int var=-1):v(a),g{}{if(var>=0)g[var]=1.;}
};
inline Dual operator+(Dual a, Dual b){
    Dual r(a.v+b.v);
    for(int i=0;i<6;i++)r.g[i]=a.g[i]+b.g[i];
    return r;
}
inline Dual operator-(Dual a, Dual b){
    Dual r(a.v-b.v);
    for(int i=0;i<6;i++)r.g[i]=a.g[i]-b.g[i];
    return r;
}
inline Dual operator*(Dual a, Dual b){
    Dual r(a.v*b.v);
    for(int i=0;i<6;i++)r.g[i]=a.g[i]*b.v+b.g[i]*a.v;
    return r;
}
inline Dual fourth(double ee, double ff, double en, double jn, double ef, double jf, double scale){
    Dual b(ee,0),c(ff,1),x(en,2),y(jn,3),z(ef,4),w(jf,5);
    Dual X=x*x,Z=z*z, Q=1.-b;
    Dual U=Q-y*y+X,V=Q*c-w*w+Z,W=x*z-y*w;
    // Means over inner eccentric anomaly weighted by (1-e cos E).
    // R=r.r, Y=(r.n)^2 and F=(r.f)^2 in units of a_inner^2.
    Dual RR=1.+5.*b+1.875*b*b;
    Dual A=(4.+3.*b)*.125, B=(19.+9.*b)*.25;
    Dual RY=A*U+B*X, RF=A*V+B*Z;
    Dual YY=.375*U*U+4.5*U*X+3.*X*X;
    Dual YF=.125*(U*V+2.*W*W)+.75*(X*V+Z*U+4.*x*z*W)+3.*X*Z;
    // Outer true anomaly average with (1+f.u)^3; T=R-Y.
    Dual TT=RR-2.*RY+YY, RT=RR-RY, TF=RF-YF;
    Dual m2=.5*RT+.375*(c*RT+2.*RF);
    Dual m4=.375*TT+.1875*(c*TT+4.*TF);
    return (-.125*scale)*(35.*m4-30.*m2+3.*RR*(1.+1.5*c));
}
