"""Local sensitivity check. Profile over a bounded neighbourhood of P, e, phase."""

from fit import *
from scipy.optimize import least_squares

V = pd.read_csv("visits.csv.gz")
a = pd.read_csv("geometry.csv").drop_duplicates("source_id")
f = pd.read_csv("fits.csv")
L = []
for row in a.itertuples():
    d = V[V.source_id == row.source_id]
    if len(d) < 20:
        continue
    for j, X in enumerate(matrices(d)[0]):
        par = f[
            (f.source_id == row.source_id) & (f.cat == row.cat) & (f.model == j)
        ].iloc[0]
        t = d.tb.values - d.tb.mean()
        l = np.sin(d.psi.values)
        m = np.cos(d.psi.values)
        y = d.y.values

        def matrix(z):
            P, e, phi = z
            return np.c_[X, H(t, l, m, P, e, phi)]

        def objective(z):
            return proj(matrix(z), y)

        bounds = ([row.P * 0.95, 0, -np.inf], [row.P * 1.05, 0.97, np.inf])
        candidates = [
            least_squares(
                objective,
                [row.P, min(0.96, row.e), par.phase + dw],
                bounds=bounds,
                max_nfev=500,
                ftol=1.0e-7,
                xtol=1.0e-7,
            )
            for dw in [0, 2.1, -2.1]
        ]
        q = min(candidates, key=lambda z: z.cost)
        B = matrix(q.x)
        b = np.linalg.lstsq(B, y, rcond=None)[0]
        P, e, w = q.x
        amp, inc, M = derived(b, P, row.M1)
        bic = len(y) * np.log(np.sum(proj(X, y) ** 2) / (2 * q.cost)) - 7 * np.log(
            len(y)
        )
        L.append(
            [
                row.source_id,
                j,
                P,
                e,
                w,
                bic,
                M,
                inc,
                b[4],
                q.success,
                abs(P / row.P - 1) > 0.04999 or e > 0.96999,
            ]
        )
pd.DataFrame(
    L, columns="source_id model P e phase bic mass i plx success edge".split()
).to_csv("local.csv", index=False)
