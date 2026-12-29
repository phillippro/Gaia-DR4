from scan import *


def eval_source(args):
    i, mode = args
    z = np.load("chain/" + i + ".npz")
    a = np.load("data/" + i + ".npz")
    q = np.load(mode + "/" + i + ".npz")
    Q = z["Q"]
    r = z["R"]
    A = a["A"]
    t, s, c, w = A.T
    rv = w > 0
    rng = np.random.default_rng(int(i) % 2147483647)
    freq = q["freq"]
    P = q["pbest"][0]
    # Scale Gaussian null channels separately. Residual df = trace of residual maker on each block.
    noise = np.ones(len(r))
    for mask in (rv, ~rv):
        if mask.sum():
            noise[mask] = max(
                1,
                np.sqrt(
                    np.sum(r[mask] ** 2) / max(1, mask.sum() - np.sum(Q[mask] ** 2))
                ),
            )
    N = 4096
    B = np.ascontiguousarray(
        np.c_[r, rng.normal(size=(len(r), N)) * noise[:, None]], dtype="f"
    )
    mx = np.zeros(N + 1)
    H = np.stack([s, c, w], axis=1)
    H = H[:, np.any(H != 0, axis=0)]
    for j in range(0, len(freq), 200):
        phase = 2 * pi * freq[j : j + 200, None] * t
        h = np.concatenate(
            [np.cos(phase)[:, :, None] * H, np.sin(phase)[:, :, None] * H], axis=2
        )
        h -= Q @ (Q.T @ h)
        U, S, _ = np.linalg.svd(h, full_matrices=False)
        U *= (S > S[:, :1] * 1e-8)[:, None, :]
        v = (
            np.ascontiguousarray(U.transpose(0, 2, 1).reshape(-1, len(t)), dtype="f")
            @ B
        ).reshape(len(h), -1, N + 1)
        mx = np.maximum(mx, np.einsum("ijk,ijk->ik", v, v).max(0))
    phase = 2 * pi * t / P
    h = np.c_[np.cos(phase)[:, None] * H, np.sin(phase)[:, None] * H]
    U = np.linalg.qr(h - Q @ (Q.T @ h))[0]

    def loo_gain(mat):
        y = r - mat @ (mat.T @ r)
        return y @ y - y**2 / np.maximum(1e-8, 1 - np.sum(mat**2, axis=1))

    gains = (loo_gain(Q) - loo_gain(np.c_[Q, U])) / max(1, z["chi"])
    return [
        i,
        mode,
        P,
        (sum(mx[1:] >= mx[0]) + 1) / (N + 1),
        noise[~rv][0],
        noise[rv][0] if rv.any() else None,
        min(gains[rv]) if rv.any() else None,
        min(gains),
        q["peaks"][0],
    ]


if __name__ == "__main__":
    v = pd.read_csv("validate.csv", dtype={"id": str})
    tasks = list(zip(v.id, v["mode"]))
    with Pool(4) as pool:
        out = pool.map(eval_source, tasks)
    table = pd.DataFrame(
        out, columns="id mode peak p_channel sAL sRV minRV minAll score".split()
    )
    table.to_csv("stress.csv", index=False)
    print(table.sort_values("p_channel").round(4).to_string(index=False))
