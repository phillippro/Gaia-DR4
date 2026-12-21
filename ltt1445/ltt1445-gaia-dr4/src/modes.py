from fit import *

for swap in [False, True]:
    if swap:
        meas[:2] = meas[:2, [2, 3, 0, 1]]

    def reg(q):
        return np.r_[residual(q), (q[12] + q[2] / sum(q[1:3]) * q[14] - 0.70) / 0.06]

    for Z in [4, 8, 11]:
        for vz in [-1.7, -0.7, 0.5, 1.4]:
            q = np.load("mainmap.npy")
            q[12] = 0.7 - 0.41 * vz
            q[13:] = Z, vz
            sol = least_squares(reg, q, x_scale="jac", max_nfev=90, ftol=1e-7)
            print(
                swap,
                Z,
                vz,
                round(sol.cost * 2, 2),
                np.round(elements(sol.x)[4:], 3),
                flush=True,
            )
