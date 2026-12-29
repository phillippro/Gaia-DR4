import numpy as np

x = np.loadtxt("AL.csv", delimiter=",", skiprows=1)
np.savez("al.npz", A=x[:, :4], y=x[:, 4], D=x[:, 5:], p=np.loadtxt("init.csv"))
