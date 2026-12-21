from fit import *
from scipy.optimize._numdiff import approx_derivative
from scipy.linalg import orth

np.random.seed(84)
q = np.load("mainP.npy")[-100:].reshape(-1, 15)
q = min(q[::7], key=lambda x: np.sum(residual(x) ** 2))
sel = i == 0


def reg(a):
    return np.r_[residual(a), (a[12] + a[2] / sum(a[1:3]) * a[14] - 0.7) / 0.06]


q = least_squares(reg, q, x_scale="jac").x
r, im, w = pred(q)
np.savetxt(
    "residuals.txt",
    np.c_[i, t, x, y, err, r],
    header="component_012 dt_year sinPA cosPA error_mas residual_AL_mas",
)
print(
    "RMS",
    np.std(r[sel]),
    "chi",
    sum((r / err) ** 2),
    sum(((im - meas) / sig[:, None]).ravel() ** 2),
)
print(im - meas)
J = approx_derivative(reg, q)
# residual() has already eliminated common position, motion, parallax
U = orth(J)
rr = reg(q)
W = np.eye(len(rr)) - U @ U.T
vec = []
pars = []
for period in np.geomspace(2, 30, 130):
    for e in [0, 0.35, 0.7]:
        for M in np.arange(10 if e else 1) * np.pi / 5:
            m = 2 * np.pi * t / period + M
            E = m.copy()
            for k in range(10):
                E -= (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
            a = np.array(
                [
                    u * v * sel / err
                    for u in (x, y)
                    for v in (np.cos(E) - e, np.sqrt(1 - e**2) * np.sin(E))
                ]
            ).T
            a -= D / err[:, None] @ (D1 @ a)
            a = np.pad(a, ((0, len(rr) - len(t)), (0, 0)))
            vec.append(orth(W @ a).T)
            pars.append([period, e, M])
vec = np.array(vec)
pars = np.array(pars)
power = np.sum((vec @ rr) ** 2, axis=1)
# simulate projected white noise and account for common modes removed
T = np.pad(D / err[:, None], ((0, len(rr) - len(t)), (0, 0)))
N = np.random.randn(len(rr), 1000)
V = orth(T)
N -= V @ (V.T @ N)
null = np.zeros(1000)
for chunk in np.array_split(vec, 50):
    null = np.maximum(null, np.sum((chunk @ N) ** 2, axis=1).max(0))
print(
    "max",
    pars[power.argmax()],
    max(power),
    "FAP",
    (1 + sum(null >= max(power))) / 1001,
    np.percentile(null, [95, 99]),
)
np.savetxt(
    "period.csv", np.c_[pars, power], delimiter=",", header="P_year,e,phase,delta_chi2"
)
np.save("null", null)
# Conditional injection test in linearized A residuals, using nearest period bin.
np.random.seed(444)
inj = []
for period in [2, 3, 5, 8, 12, 20, 30]:
    ind = np.argmin(abs(pars[:, 0] - period))
    sub = vec[ind : ind + 21].reshape(-1, len(rr))
    count = 1000
    noise = sub @ N
    ph = np.random.uniform(0, 2 * np.pi, count)
    e = np.random.uniform(0, 0.7, count)
    omega, Omega = np.random.uniform(0, 2 * np.pi, (2, count))
    ci = np.random.uniform(-1, 1, count)
    M = 2 * np.pi * t[:, None] / period + ph
    E = M.copy()
    for k in range(10):
        E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    X = np.cos(E) - e
    Y = np.sqrt(1 - e * e) * np.sin(E)
    U = X * np.cos(omega) - Y * np.sin(omega)
    V = (X * np.sin(omega) + Y * np.cos(omega)) * ci
    signal = (
        (U * np.cos(Omega) - V * np.sin(Omega)) * x[:, None]
        + (U * np.sin(Omega) + V * np.cos(Omega)) * y[:, None]
    ) * (sel / err)[:, None]
    model = sub[:, : len(t)] @ signal
    for mass in [0.05, 0.1, 0.2, 0.3, 0.5, 1, 2, 3, 5, 10, 20, 40, 80]:
        m = mass / 1047.35
        alpha = 145.575 * m * (period / (q[0] + m)) ** (2 / 3)
        detected = ((noise + alpha * model).reshape(21, 4, count) ** 2).sum(1).max(
            0
        ) > np.percentile(null, 95)
        inj.append([period, mass, alpha, detected.mean()])
pd.DataFrame(inj, columns="period_yr mass_Mj alpha_mas fraction".split()).to_csv(
    "injection.csv", index=False
)
