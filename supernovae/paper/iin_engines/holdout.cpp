// Optical block deletion. Keep all infrared visits and all optical data
// outside rest days 300–650. The full-data evaluator is used only after fitting.
#define main frozen_main
#include "controls/smc.cpp"
#undef main

bool withheld(const Datum& d){return d.band<5 && d.t>=300. && d.t<=650.;}
Data training(Data d){
    d.obs.erase(remove_if(d.obs.begin(),d.obs.end(),withheld),d.obs.end());
    require(d.obs.size()==178,"holdout size");
    return d;
}
double interp(const Data& d,const vector<double>& f,int band,double t){
    int last=-1;
    for(size_t j=0;j<d.obs.size();j++){
        auto& o=d.obs[j];
        if(o.band!=band||!withheld(o))continue;
        if(o.t>=t){
            require(last>=0,"left bracket");
            return lin(f[last],f[j],(t-d.obs[last].t)/(o.t-d.obs[last].t));
        }
        last=int(j);
    }
    throw runtime_error("right bracket");
}
int main(int argc,char** argv){
    require(argc==7,"holdout MODEL MODE N SWEEPS SEED OUTPUT_PREFIX");
    Data full;
    Data train=training(full);
    Model model(atoi(argv[1]),atoi(argv[2]));
    require(model.mode==0||model.mode==5||model.mode==6,"nominal families only");
    string base=argv[6];
    Run run(train,model,atoi(argv[3]),atoi(argv[4]),atoll(argv[5]),base);
    run.run();
    Likelihood predict(full,model);
    vector<vector<double>> y(full.obs.size());
    vector<double> gr,hr;
    for(auto& draw:run.pop){
        vector<double> f;
        predict(draw.unpack(model.dim),&f);
        for(size_t j=0;j<f.size();j++)if(withheld(full.obs[j]))y[j].push_back(f[j]);
        gr.push_back(interp(full,f,0,518.)/interp(full,f,0,351.));
        hr.push_back(interp(full,f,4,518.)/interp(full,f,4,351.));
    }
    ofstream pred(base+".held"),rat(base+".ratio");
    require(pred&&rat,"test output");
    pred<<setprecision(12)<<"i,q05,q16,q50,q84,q95\n";
    rat<<setprecision(12)<<"channel,q05,q16,q50,q84,q95\n";
    auto write=[](ostream& os,const vector<double>& vals){
        for(double p:{.05,.16,.5,.84,.95})os<<","<<quant(vals,p);
        os<<"\n";
    };
    for(size_t j=0;j<y.size();j++)if(!y[j].empty()){
        pred<<j;write(pred,y[j]);
    }
    rat<<"G";write(rat,gr);
    rat<<"Ha";write(rat,hr);
    pred.close();rat.close();
    require(pred.good()&&rat.good(),"save tests");
    return 0;
}
