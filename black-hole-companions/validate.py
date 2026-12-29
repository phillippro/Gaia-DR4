from scan import *


def check(x):
    i, k = x
    q = np.load(k + "/" + i + ".npz")
    d = np.load("data/" + i + ".npz")
    z = np.load("chain/" + i + ".npz")
    t, s, c, r = d["A"].T
    Q = z["Q"]
    R = z["R"] / max(1, np.sqrt(z["chi"]))
    freq = q["freq"]
    rng = np.random.default_rng(int(i) % 2000003)
    N = 16384
    W = rng.choice([-1.0, 1.0], (len(t), N)) * R[:, None]
    B = np.ascontiguousarray(np.c_[R, W], dtype="f")
    peaks = np.zeros(N + 1)
    H = np.stack([s, c, r], axis=1)
    H = H[:, np.any(H != 0, axis=0)]
    for j in range(0, len(freq), 180):
        phase = 2 * pi * freq[j : j + 180, None] * t
        h = np.concatenate(
            [np.cos(phase)[:, :, None] * H, np.sin(phase)[:, :, None] * H], axis=2
        )
        h -= Q @ (Q.T @ h)
        U, S, _ = np.linalg.svd(h, full_matrices=False)
        U *= (S > S[:, :1] * 1e-8)[:, None, :]
        mat = np.ascontiguousarray(U.transpose(0, 2, 1).reshape(-1, len(t)), dtype="f")
        v = (mat @ B).reshape(len(h), -1, len(peaks))
        peaks = np.maximum(peaks, np.einsum("ijk,ijk->ik", v, v).max(0))
    assert abs(peaks[0] - q["peaks"][0]) < 0.002
    return (
        i,
        k,
        q["pbest"][0],
        peaks[0],
        (1 + sum(peaks[1:] >= peaks[0])) / (N + 1),
        np.quantile(peaks[1:], 0.99),
    )


if __name__ == "__main__":
    x = pd.read_csv("sensitivity.csv", dtype={"id": str})
    tasks = [
        (r.id, r.mode)
        for r in x.itertuples()
        if r.mass == 1 and (r.power > r.cut or r.pg < 0.01)
    ]
    with Pool(4) as pool:
        v = pool.map(check, tasks)
    t = pd.DataFrame(v, columns="id mode peak power p16k q99".split())
    t.to_csv("validate.csv", index=False)
    print(t.sort_values("p16k").head())
