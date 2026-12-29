from scipy.integrate._ivp import dop853_coefficients as d
with open('coef.h','w') as f:
 for name,z in [('A',d.A[:12,:12]),('B',d.B)]:
  f.write('constexpr double '+name+('[12][12]' if z.ndim==2 else '[12]')+'='+repr(z.tolist()).replace('[','{').replace(']','}')+';\n')
