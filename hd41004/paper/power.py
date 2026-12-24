"""Can these scans discriminate the two periods when one is injected?

Equal class weights. Simulations condition on the CORALIE sample and the
selected Gaia windows. The classification statistic is the difference in
full-data astrometric log marginal ratios, without RV period odds. The two
candidate models and nuisance space are the same as in predict.py.
"""
import argparse
import numpy as np
from observations import b, CACHE, OUT
from predict import design, PERIODS, projected, orbits
from injection import Experiment

LOG10 = np.log(10.0)


def noise_models(d, Q, n, rng):
    R = Q @ Q.T
    r = R @ d["empirical"]
    sig = np.linalg.norm(r) / np.sqrt(Q.shape[1])
    # Cluster HC2-type adjustment using (I-H_gg)^(-1/2) per group.
    G = d["group"]
    wild = np.zeros((n, len(r)))
    for g in np.unique(G):
        ind = np.flatnonzero(G == g)
        val, vec = np.linalg.eigh(R[np.ix_(ind, ind)])
        if val.min() < 1e-6:
            raise ValueError("unidentifiable group")
        u = vec @ ((vec.T @ r[ind]) / np.sqrt(val))
        wild[:, ind] = rng.choice([-1.0, 1.0], (n, 1)) * u
    return {"gaussian": rng.normal(0, sig, (n, len(r))), "group_sign": wild}, sig


def compare(Y, S):
    """Rows of Y and S are observations and models in orthonormal residual space."""
    nu = Y.shape[1]
    pred = []
    ess = []
    sq = np.einsum("ij,ij->i", S, S)
    # Each bank has pairs of opposing nodes, but the calculation works for any S.
    for i in range(0, len(Y), 64):
        A = Y[i : i + 64]
        null = np.sum(A * A, axis=1)
        ratio = 1 + (sq[None, :] - 2 * (A @ S.T)) / null[:, None]
        if np.any(ratio <= 0):
            raise ValueError("bad residual norm")
        w = ratio ** (-nu / 2)
        pred.append(np.log(np.mean(w, axis=1)))
        ess.append(w.sum(axis=1) ** 2 / np.einsum("ij,ij->i", w, w))
    return np.concatenate(pred), np.concatenate(ess)


def signal(ex, period, n, rng):
    d = ex.real
    a = np.load(CACHE / f"rv_trend_{period}_79.npy")
    rv = a[rng.choice(len(a), n, replace=False)]
    ci = rng.uniform(-1, 1, n)
    node = rng.uniform(0, b.TAU, n)
    al, ac, alpha = projected(rv, ci, node, d["bjd_tcb"], d["h"])
    jac = np.load(CACHE / "response.npy")[0, :, 0]
    proxy = ex.linear(al, ac, jac)
    return al, proxy, alpha


def stats(ln, ess, truth, noise, response, which, sigma):
    sign = 1 if truth == 821 else -1
    diff = ln[:, 0] - ln[:, 1]
    strong = np.max(ln, axis=1) > LOG10
    correct = diff * sign > 0
    d = dict(
        recovery=which,
        truth=truth,
        noise=noise,
        response=response,
        n=len(diff),
        sigma_mas=sigma,
        choose_821=int(sum(diff > 0)),
        choose_963=int(sum(diff < 0)),
        prefer_821_10=int(sum(diff > LOG10)),
        prefer_963_10=int(sum(diff < -LOG10)),
        prefer_any_vs_null_10=int(sum(strong)),
        median_delta=np.median(diff),
        min_ess_05=np.percentile(ess.min(axis=1), 5),
        low_ess=int(sum(ess.min(axis=1) < 50)),
    )
    if truth:
        d.update(
            correct=int(sum(correct)),
            accuracy=np.mean(correct),
            decisive_correct=int(sum(diff * sign > LOG10)),
            decisive_wrong=int(sum(diff * sign < -LOG10)),
        )
    else:
        d.update(correct="", accuracy="", decisive_correct="", decisive_wrong="")
    return d


def simulate(n=2048, bank=8192):
    ex = Experiment()
    d = ex.real
    X = design(d)
    Q = np.linalg.qr(X, mode="complete")[0][:, X.shape[1] :]
    rng = np.random.default_rng(41004)
    # Independent halves of the orientation bank for a convergence check.
    # Seed 79 supplies injected RV draws. Only seed 31 enters the search.
    def bank_for(p):
        al = orbits(d, "trend", p, 31, 1)[0]
        if 2 * bank > len(al) or bank % 2:
            raise ValueError("bank size")
        j = np.r_[: bank // 2, len(al) // 2 : len(al) // 2 + bank // 2]
        return np.stack([al[j] @ Q, al[j + bank // 2] @ Q])

    fitted = [bank_for(p) for p in PERIODS]
    results = []
    transfer = []
    cases = []
    draws = []
    for truth in (0, *PERIODS):
        noises, sigma = noise_models(d, Q, n, rng)
        options = {"none": np.zeros((n, len(d["t"])))}
        if truth:
            al, proxy, alpha = signal(ex, truth, n, rng)
            options = {"ideal": al, "proxy": proxy}
            u, v = al @ Q, proxy @ Q
            norm = lambda a: np.linalg.norm(a, axis=1)
            gain = (u * v).sum(axis=1) / norm(u) ** 2
            rem = norm(u) / norm(al)
            for key, value in [
                ("alpha_mas", alpha),
                ("fraction_left", rem),
                ("gain", gain),
                ("projected_rms_mas", norm(u) / np.sqrt(len(X))),
                ("projected_snr", norm(u) / sigma),
            ]:
                x = np.percentile(value, [5, 16, 50, 84, 95])
                transfer.append(
                    dict(
                        P=truth,
                        quantity=key,
                        n=n,
                        **{f"p{i}": a for i, a in zip((5, 16, 50, 84, 95), x)},
                    )
                )
        for name, z in noises.items():
            for response, motion in options.items():
                Y = (z + motion) @ Q
                ls = []
                size = []
                for k in (0, 1):
                    r = [compare(Y, trial[k]) for trial in fitted]
                    ln, ess = [np.stack(vals, axis=1) for vals in zip(*r)]
                    results.append(stats(ln, ess, truth, name, response, k + 1, sigma))
                    ls.append(ln)
                    size.append(ess)
                full = np.logaddexp(*ls) - np.log(2.0)
                wt = [np.exp(logf - full) / 2 for logf in ls]
                ef = 1 / sum(w * w / e for w, e in zip(wt, size))
                correct = (full[:, 0] > full[:, 1]) == (truth == 821)
                record = stats(full, ef, truth, name, response, "pooled", sigma)
                results.append(record)
                print(
                    truth,
                    name,
                    response,
                    record["correct"],
                    record["prefer_821_10"],
                    record["prefer_963_10"],
                    record["low_ess"],
                    flush=True,
                )
                good = ef.min(axis=1) >= 50
                disagreement = (ls[0][:, 0] - ls[0][:, 1]) * (ls[1][:, 0] - ls[1][:, 1]) < 0
                cases.append(
                    dict(
                        truth=truth,
                        noise=name,
                        response=response,
                        n=n,
                        disagree=int(sum(disagreement)),
                        n_good=int(sum(good)),
                        correct_good=int(sum(good & correct)) if truth else "",
                        median_abs_delta_banks=np.median(
                            abs((ls[0][:, 0] - ls[0][:, 1]) - (ls[1][:, 0] - ls[1][:, 1]))
                        ),
                    )
                )
                if truth:
                    for a, c in [(0.0, 0.15), (0.15, 0.30), (0.30, 1e9)]:
                        sel = (alpha >= a) & (alpha < c)
                        draws.append(
                            dict(
                                truth=truth,
                                noise=name,
                                response=response,
                                lower_alpha=a,
                                upper_alpha=c if a < 0.3 else "",
                                n=int(sum(sel)),
                                correct=int(sum(correct[sel])),
                                low_ess=int(sum(~good[sel])),
                            )
                        )
                b.write_table(OUT / "classification.tsv", results)
                b.write_table(OUT / "classification_checks.tsv", cases)
    b.write_table(OUT / "classification_bins.tsv", draws)
    b.write_table(OUT / "transfer.tsv", transfer)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--trials", type=int, default=2048)
    p.add_argument(
        "--bank", type=int, default=8192, help="per independent half, including opposing nodes"
    )
    args = p.parse_args()
    simulate(args.trials, args.bank)
