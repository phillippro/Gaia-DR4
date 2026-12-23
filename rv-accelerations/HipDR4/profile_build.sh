set -eu
python make_dark.py
for pair in "orbit freeprof" "dark darkprof";do
 set -- $pair
 sed -e "s/PYBIND11_MODULE(c$1,m)/PYBIND11_MODULE($2,m)/" -e 's/class_<Fit>(m,"Fit")/class_<Fit>(m,"Fit",py::module_local())/' -e '/Matrix<double,8,1> g=normal.block/a\    if(hi==lo){A.row(0).setZero();A.col(0).setZero();A(0,0)=1;g(0)=0;}' $1.cpp > $2.cpp
 sed "s/orbit.cpp -o corbit/$2.cpp -o $2/g" build.sh | bash
done
