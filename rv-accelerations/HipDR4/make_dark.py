"""Build the dark-companion version of corbit, with a deterministic K at a fixed parallax."""
from pathlib import Path
s=Path('orbit.cpp').read_text()
s=s.replace('M a,Q,tr;V y;', 'M a,Q,tr;V y;double plx;')
s=s.replace('Fit(M obs,M q,V v):','Fit(M obs,M q,V v,double par):plx(par),')
s=s.replace('K=p(7);','K=amp*freq*4.74047046*std::abs(si)/(plx*f);')
s=s.replace('J(j,8)=v;', '''J(j,1)-=K*v;
    J(j,2)+=K*v*e/(1.-e*e);
    J(j,4)=K*v;J(j,5)=amp*freq*4.74047046*ci*(si>=0?1.:-1.)/(plx*f)*v;
    J(j,8)=0.;''')
s=s.replace('if(p(7)<0){p(7)=-p(7);p(5)+=M_PI;p(6)+=M_PI;}','p(7)=exp(p(3)-p(0))*tau*4.74047046*sin(p(4))/(plx*sqrt(1.-p(1)*p(1)));')
s=s.replace('PYBIND11_MODULE(corbit,m)','PYBIND11_MODULE(cdark,m)').replace('py::init<M,M,V>()','py::init<M,M,V,double>()').replace('class_<Fit>(m,"Fit")','class_<Fit>(m,"Fit",py::module_local())')
Path('dark.cpp').write_text(s)
