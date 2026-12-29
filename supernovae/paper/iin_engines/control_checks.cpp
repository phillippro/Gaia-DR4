// Regression and physical limits of the additional cases.
#include "controls/model.hpp"
int main(){
    Data d;
    mt19937_64 gen(1907);
    uniform_real_distribution<double> U;
    for(int k=0;k<50;k++){
        Vec u{};for(double& x:u)x=U(gen);
        Vec ref=u;
        ref[24]=0.; // baseline gap coordinate
        for(int base : {0,3,8}){
            Model m(4,base), c(4,base==0?5:base==3?9:11);
            Physical p(c,u);
            require(p.winds[0].end==p.winds[1].start,"boundary");
            require(p.zone(p.winds[0].end)==1,"contiguous zones");
            double a=Likelihood(d,m)(ref).ll,b=Likelihood(d,c)(u).ll;
            require(a==b,"gap zero limit");
            m=Model(3,base);c=Model(3,base==0?6:base==3?10:12);
            ref=u;ref[24]=u[21]; // late efficiency equals initial value
            a=Likelihood(d,m)(u).ll;b=Likelihood(d,c)(ref).ll;
            require(abs(a-b)<1.e-9*(1+abs(a)),"constant efficiency limit");
            p=Physical(c,u);
            double e=u[21]*.95+.05,late=u[24]*.95+.05;
            auto& w=p.winds[0];
            double midpoint=p.heat(p.transition,0)/w.power(p.transition)*e;
            require(abs(midpoint-.5*(e+late))<1.e-10,"efficiency midpoint");
            require(p.injected()<=p.ek,"efficiency bound");
            if(base==8)require(p.val[8]<=12000.&&p.val[9]<=12000.,"temperature cap");
            ref=u;ref[24]=0.;
        }
        for(int m : {1,2,5}){
            Physical a(Model(m,0),u),b(Model(m,7),u);
            require(b.heat(2400.,-1)>=a.heat(2400.,-1),"full deposition");
            require(b.heat(0.,-1)==a.heat(0.,-1),"early deposition");
        }
    }
    cout<<"PASS control limits"<<endl;
}
