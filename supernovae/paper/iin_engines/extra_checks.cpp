#include "extra/model.hpp"
int main(){
    Data d; Vec u{};u.fill(.5);
    for(int mode=13;mode<=18;mode++){
        bool wind=mode%2==0;
        Model m(wind?3:4,mode);
        Physical p(m,u);vector<double> pred;
        auto r=Likelihood(d,m)(u,&pred);
        require(isfinite(r.ll)&&pred.size()==(mode<=14?192:230),"selection");
        require(m.dim==(mode<=14?20:26),"dimension");
        require(abs(p.D-((mode==15||mode==16)?34.8:53.2))<1.e-9,"distance");
        if(wind){
            int b=mode==14?1:mode==16?2:4;
            double ref=Likelihood(d,Model(3,b))(u).ll;
            require(abs(ref-r.ll)<1.e-8,"constant efficiency reduction");
        }else{
            require(p.winds[0].end==p.winds[1].start,"gap zero");
        }
    }
    cout<<"PASS optical and distance controls"<<endl;
}
