// Kepler search using whitened AL, RV and linear Gaussian nuisance parameters.
#include <pybind11/pybind11.h>
#include <pybind11/eigen.h>
#include <Eigen/Dense>
#include <cmath>
#include <vector>
#include <algorithm>
namespace py=pybind11;
using namespace Eigen;
using namespace std;
using V=VectorXd;using M=MatrixXd;
using R=Matrix<double,Dynamic,Dynamic,RowMajor>;
constexpr double tau=2*M_PI;
inline void kep(double m,double e,double& x,double& y,double& d){
 m-=tau*nearbyint(m/tau);
 double u=m+copysign(.85*e,m);
 for(int j=0;j<7;++j){
  sincos(u,&y,&x);
  double r=u-e*y-m; d=1-e*x;
  double z=r/(d-.5*r*e*y/d);
  u-=z;if(abs(z)<1.e-11)break;
 }
 sincos(u,&y,&x);d=1-e*x;
}
// t, east AL weight, north AL weight, RV weight (last two zero for prior rows)
struct Fit {
 M a,Q,tr;V y;
 void compress(M T){tr=T;}
 void apply(M &Z){
  if(tr.rows()){
    M z=tr*Z.topRows(tr.cols());
    Z.topRows(tr.cols()).setZero(); Z.topRows(tr.rows())=z;
  }
 }
 int n;
 Fit(M obs,M q,V v):a(obs),Q(q),y(v),n(obs.rows()){
  y-=Q*(Q.transpose()*y);
 }
 M grid(M g){
  M Z(n,6),S(g.rows(),11),B(Q.cols(),6);
  for(int k=0;k<g.rows();k++){
   double freq=tau/exp(g(k,0)),e=g(k,1),ph=g(k,2),f=sqrt(1-e*e);
   for(int i=0;i<n;i++){
    double x,b,d;kep(freq*a(i,0)+ph,e,x,b,d);x-=e;b*=f;
    Z(i,0)=a(i,2)*x;Z(i,1)=a(i,1)*x;Z(i,2)=a(i,2)*b;Z(i,3)=a(i,1)*b;
    Z(i,4)=a(i,3)*(x/d+e);Z(i,5)=a(i,3)*b/d;
   }
   apply(Z); B.noalias()=Q.transpose()*Z;
   Matrix4d A=Z.leftCols(4).transpose()*Z.leftCols(4)-B.leftCols(4).transpose()*B.leftCols(4);
   Matrix2d D=Z.rightCols(2).transpose()*Z.rightCols(2)-B.rightCols(2).transpose()*B.rightCols(2);
   A.diagonal().array()+=1e-10;D.diagonal().array()+=1e-10;
   Vector4d u=Z.leftCols(4).transpose()*y,p=A.ldlt().solve(u);
   Vector2d w=Z.rightCols(2).transpose()*y,l=D.ldlt().solve(w);
   double b=p(1)-p(2),c=p(1)+p(2),aa=p(0)+p(3),dd=p(0)-p(3);
   double r=hypot(aa,b),s=hypot(dd,c),o=atan2(b,aa),h=atan2(c,dd),om=.5*(o-h);
   Vector2d v(cos(om),-sin(om));
   double z=(w.dot(v))/(v.dot(D*v)+1e-14);
   S.row(k)<<g(k,0),e,ph,log(max(1.e-6,.5*(r+s))),acos(clamp((r-s)/(r+s+1.e-20),-1.,1.)),.5*(o+h),om,z,u.dot(p),w.dot(l),z*w.dot(v);
  }
  return S;
 }
 void eval(const V& p,M& J){
  double freq=tau/exp(p(0)),e=p(1),ph=p(2),f=sqrt(1-e*e),amp=exp(p(3)),si=sin(p(4)),ci=cos(p(4)),sn=sin(p(5)),cn=cos(p(5)),sw=sin(p(6)),cw=cos(p(6)),K=p(7);
  for(int j=0;j<n;j++){
   double A=freq*a(j,0),cu,su,d;
   kep(A+ph,e,cu,su,d);
   double X=cu-e,Y=su*f,x=X*cw-Y*sw,z=X*sw+Y*cw,xe=-cw+e*su/f*sw,ze=-sw-e*su/f*cw;
   double xu=-su*cw-f*cu*sw,zu=-su*sw+f*cu*cw;
   if(a(j,3)==0){
    double L=amp*(a(j,2)*cn+a(j,1)*sn),T=amp*(a(j,1)*cn-a(j,2)*sn),val=L*x+T*ci*z;
    double dm=(L*xu+T*ci*zu)/d;
    J(j,0)=val;J(j,1)=-A*dm;J(j,2)=su*dm+L*xe+T*ci*ze;J(j,3)=dm;
    J(j,4)=val;J(j,5)=-si*T*z;J(j,6)=T*x-L*ci*z;J(j,7)=-L*z+T*ci*x;J(j,8)=0.;
   }else{
    double w=a(j,3),dm=w*K*(xu-x*e*su/d)/(d*d),v=w*(x/d+e*cw);
    J(j,0)=K*v;J(j,1)=-A*dm;J(j,2)=su*dm+w*K*(xe/d+x*cu/(d*d)+cw);J(j,3)=dm;
    J(j,4)=J(j,5)=J(j,6)=0;J(j,7)=w*K*(-z/d-e*sw);J(j,8)=v;
   }
  }
  apply(J); M B=Q.transpose()*J;J.noalias()-=Q*B;
  J.col(0)-=y;
 }
 M deriv(V p){
  M J(n,9);eval(p,J);return J;
 }
 M opt(M seeds,double lo,double hi,int steps){
  M output(seeds.rows(),10),J(n,9),J2(n,9);
  for(int j=0;j<seeds.rows();j++){
   V p=seeds.row(j).head(8).transpose(); p(0)=clamp(p(0),lo,hi);p(1)=clamp(p(1),-.95,.95);
   eval(p,J);double val=J.col(0).squaredNorm(),lambda=.003;
   int step=0;
   for(;step<steps;){
    Matrix<double,9,9> normal=J.transpose()*J;
    Matrix<double,8,8> A=normal.bottomRightCorner<8,8>();
    Matrix<double,8,1> g=normal.block<8,1>(1,0);
    bool done=false;
    while(step<steps){
     step++;
     Matrix<double,8,8> B=A;
     B.diagonal().array()+=lambda*(A.diagonal().array()+1.e-7);
     V d=B.ldlt().solve(g);
     V t=p-d;
     t(0)=clamp(t(0),lo,hi);t(1)=clamp(t(1),-.972,.972);
     t(3)=clamp(t(3),-9.,9.);t(7)=clamp(t(7),-500.,500.);
     eval(t,J2);double next=J2.col(0).squaredNorm();
     if(next<val){
      done=(val-next<1.e-7*(val+1.));val=next;p=t;J.swap(J2);lambda=max(1.e-9,lambda*.28);break;
     }
     lambda*=7.;if(lambda>1.e10){done=true;break;}
    }
    if(done)break;
   }
   if(p(1)<0){p(1)=-p(1);p(2)+=M_PI;p(6)+=M_PI;}
   p(4)=acos(clamp(cos(p(4)),-1.,1.));
   if(p(7)<0){p(7)=-p(7);p(5)+=M_PI;p(6)+=M_PI;}
   for(int f:{2,5,6})p(f)-=tau*floor(p(f)/tau);
   output.row(j)<<p.transpose(),val,step;
  }
  return output;
 }
};
PYBIND11_MODULE(corbit,m){
 py::class_<Fit>(m,"Fit").def(py::init<M,M,V>()).def("compress",&Fit::compress).def("grid",&Fit::grid,py::call_guard<py::gil_scoped_release>()).def("opt",&Fit::opt,py::call_guard<py::gil_scoped_release>()).def("deriv",&Fit::deriv);
}
