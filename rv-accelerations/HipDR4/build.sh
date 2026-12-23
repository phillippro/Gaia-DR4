set -eu
p=$(python -c 'import site,pathlib;print(next(p for p in [pathlib.Path(f)/"cmeel.prefix/include/eigen3" for f in [site.USER_SITE]+site.getsitepackages()] if p.exists()))')
g++ -O3 -DEIGEN_DONT_PARALLELIZE -DNDEBUG -fno-math-errno -march=native -fPIC -shared -std=c++17 -I"$p" $(python -m pybind11 --includes) orbit.cpp -o corbit$(python -c 'import sysconfig;print(sysconfig.get_config_var("EXT_SUFFIX"))')
