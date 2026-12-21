from lc import *
from astropy.timeseries import LombScargle

for s in S:
    a = np.load("s%d.npz" % s)
    t = a["t"]
    b = a["b"]
    M = a["M"][:, :12]
    Q = np.linalg.qr(M)[0]
    y = b - Q @ (Q.T @ b)
    f = np.linspace(0.2, 2, 2500)
    ls = LombScargle(t, y)
    power = ls.power(f)
    print(s, 1 / f[power.argmax()], power.max())
