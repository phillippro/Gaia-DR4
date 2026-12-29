from joint import *

freq = np.linspace(1 / 12.5, 1 / 0.95, 6001)


def basis(f, D, w):
    Q = np.linalg.qr(np.c_[D, f.jac])[0]
    te = model(f.x, True)
    phase = 2 * pi * freq[:, None] * te[N:]
    H = np.zeros((len(freq), len(w), 2))
    H[:, N : N + len(z), :] = (
        np.stack([np.sin(phase), np.cos(phase)], axis=2) * w[N : N + len(z), None]
    )
    H -= Q @ (Q.T @ H)
    H = np.linalg.qr(H)[0]
    return np.ascontiguousarray(H.transpose(0, 2, 1).reshape(-1, len(w)), dtype="f"), te


def check(a):
    name, act, omit, alt = a
    if alt:
        rv.loc[z == "E23", "rv"] = rv.loc[z == "E23", "velocity"]
    f, D, w, res, sig = fit(act, omit, alt)
    U, t = basis(f, D, w)
    R = f.fun
    power = ((U @ R).reshape(-1, 2) ** 2).sum(1)
    if alt:
        rv.loc[z == "E23", "rv"] = rv.loc[z == "E23", "initial"]
    rng = np.random.default_rng(105)
    null = []
    for j in range(16 if name == "full" else 4):
        b = (
            rng.choice([-1.0, 1.0], (len(R), 256)) * R[:, None]
            if j % 2
            else rng.normal(size=(len(R), 256))
        )
        v = (U @ b.astype("f")).reshape(len(freq), 2, -1)
        null.extend((v[:, 0] ** 2 + v[:, 1] ** 2).max(0))
    null = np.array(null).reshape(-1, 2, 256).transpose(1, 0, 2).reshape(2, -1)
    best = []
    for k in np.argsort(-power):
        if all(abs(freq[k] - freq[l]) > 0.004 for l in best):
            best.append(k)
        if len(best) >= 8:
            break
    print(
        name,
        1 / freq[best],
        power[best],
        (1 + (null >= max(power)).sum(axis=1)) / (1 + null.shape[1]),
        np.quantile(null, 0.99, axis=1),
        flush=True,
    )
    np.savez(
        "search_" + name,
        power=power,
        null=null,
        best=best,
        p=f.x,
        sig=sig,
        R=R,
        freq=freq,
    )


if __name__ == "__main__":
    for args in [
        ("full", True, "", False),
        ("noact", False, "", False),
        ("early", True, "E25", False),
        ("template", True, "", True),
    ]:
        check(args)
