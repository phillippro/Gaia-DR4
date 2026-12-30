"""Relaxed necessary condition for any subset of full-network dates, and amplitude controls."""

from analyse import *


def run(tag, mode, amp=1):
    a = load(tag, mode)
    bank = bank_for(tag, mode)
    n = len(next(iter(a.values()))[0])
    draws = np.load("network_draws_" + tag + ".npz")
    total = np.zeros((n, 2, len(bank)), int)
    results = []
    marks = []
    for cy, (s, y) in a.items():
        v = y[:, 1] * amp
        z = (v[:, None, :] + y[:, 4:6]) / np.sqrt(np.maximum(y[:, None, 0], 1e-7))
        offset = np.abs(s[:, 5, None] - bank[:, 0])
        valid = (
            (offset <= 30)
            & (offset <= np.maximum(draws["duration"][:n, None], bank[:, 1]) * 0.5)
            & (v > 0)
            & (y[:, 0] > 1e-7)
        )
        passed = (z >= 2) & valid[:, None, :]
        total += passed
        marks.append(passed.any(axis=2))
    loose = total.max(axis=2) >= 2
    mu, se = cluster(loose)
    return dict(
        target=tag,
        mode=mode,
        upper_two_votes=mu,
        upper_se=se,
        upper_any_template=(np.sum(marks, axis=0) >= 2).mean(),
    )


if __name__ == "__main__":
    out = []
    for t in "NS":
        for mode in ["base", "clear", "poor", "excellent", "redhalf"]:
            out.append(run(t, mode))
    pd.DataFrame(out).to_csv(D / "limits.csv", index=False, float_format="%.10g")
    print(pd.DataFrame(out))
    # When all white, OU and step scales are multiplied by f, the matched
    # signal-to-noise grows as 1/f. Relative information and null scores are unchanged.
    result = []
    for t in "NS":
        a = load(t, "base")
        for scale in [0.8, 0.6, 0.5, 0.4, 0.3, 0.2]:
            d = {c: (s, y.copy()) for c, (s, y) in a.items()}
            for s, y in d.values():
                y[:, 1] /= scale
            r = estimate(t, "base", d)
            for line in r:
                line["noise_scale"] = scale
            result += r
    pd.DataFrame(result).to_csv(D / "scaled.csv", index=False, float_format="%.10g")
