"""Analytic, synthetic tests of the endpoint and mixture arithmetic. No observed quantities."""
import numpy as np
from scipy.special import logsumexp, softmax
from bridge import Run, evaluate, mixture, infer, root, bridge_checks, jackknife
from core import CASES, supported


def examples():
    rng = np.random.default_rng(81744)
    n = 1024
    x = np.linspace(-4.0, 4.0, n)
    parent = np.arange(n) // 2
    a = softmax(-0.5 * x * x)
    # Known discrete distributions with large log offsets and unequal sample counts.
    Y = np.column_stack(
        [-0.5 * (x - (j + 1) * 0.08) ** 2 - 240.0 + 32.0 * j for j in range(len(CASES))]
    )
    Y[:, -1] = 0.0
    f = logsumexp(Y, b=a[:, None], axis=0)
    b = softmax(Y[:, 0] + np.log(a))
    c = 21.5
    A = [Run(20 + i, -70.0, a, parent, Y, np.zeros_like(Y)) for i in range(4)]
    B = [Run(40 + i, -70.0 + f[0] + c, b, parent, Y, np.zeros_like(Y)) for i in range(3)]
    z, t, d, p = infer(A, B, c, True)
    assert len(d) == 7 and len(p) == 12
    for k in ("direct", "bridge", "forward", "backward"):
        assert abs(z[k] - f[0]) < 1.0e-8 and z[k + "_scale"] < 1.0e-8
    assert z["support"] and z["forward_support"] and z["backward_support"]
    for k, (name, u) in enumerate(t.items()):
        assert name == CASES[k] and abs(u["ratio"] - f[k]) < 1.0e-8
        assert abs(u["change"] - f[k] + f[0]) < 1.0e-8 and u["support"]
    # Perturb the density for every A/B point and verify enclosures at both anchors.
    for group in (A, B):
        for r in group:
            r.bound[:, :-1] = rng.uniform(0.0001, 0.002, size=(n, len(CASES) - 1))
    z = evaluate(A, B, c)
    t = mixture(A, B, z)
    for trial in range(20):

        def perturb(r):
            eta = rng.uniform(-1.0, 1.0, size=r.value.shape) if trial >= 2 else 2.0 * trial - 1.0
            return Run(r.seed, r.logw, r.w, r.parent, r.value + r.bound * eta, np.zeros_like(r.value))

        aa = [perturb(r) for r in A]
        bb = [perturb(r) for r in B]
        q = evaluate(aa, bb, c)
        assert z["lo"] <= q["bridge"] <= z["hi"]
        for k, row in mixture(aa, bb, q).items():
            assert t[k]["lower"] - 1.0e-10 <= row["ratio"] <= t[k]["upper"] + 1.0e-10
            assert t[k]["change_lo"] - 1.0e-10 <= row["change"] <= t[k]["change_hi"] + 1.0e-10
    # The solution is invariant to the number of duplicate draws within each parent.
    def doubled(r):
        a = [np.repeat(v, 2, axis=0) for v in (r.w * 0.5, r.parent, r.value, r.bound)]
        return Run(r.seed, r.logw, *a)

    z1 = evaluate([doubled(r) for r in A], B, c)
    for k in ("lo", "hi", "bridge"):
        assert abs(z1[k] - z[k]) < 1.0e-9
    alt = bridge_checks([doubled(r) for r in A], B, z1)
    ref = bridge_checks(A, B, z)
    assert max(abs(alt[k] - ref[k]) for k in alt) < 1.0e-7
    # An endpoint concentrated on one parent must fail, even with many rows.
    A[0].parent = np.zeros(n, dtype=int)
    zz, tt, *_ = infer(A, B, c, True)
    assert zz["support"] == 0 and zz["min_ess"] < 1.1 and zz["max_peak"] > 0.98
    assert not any(v["support"] for v in tt.values())
    assert supported(100, 0.049, 0.999) and not any(
        (supported(99.0, 0.01, 0.1), supported(115, 0.05, 0.1), supported(111, 0.04, 1.0))
    )
    # Test log-domain fallback and jackknife for different group sizes.
    assert (
        abs(root((np.array([-1050.0]), np.ones(1)), (np.array([950.0]), np.ones(1)))[0] + 50.0)
        < 1.0e-8
    )
    data = [[1.0, 2.0, 5.0], [0.1, 0.2, 0.3, 0.4]]
    target = sum((len(q) - 1.0) / len(q) * sum((v - np.mean(q)) ** 2 for v in q) for q in data)
    assert abs(jackknife(data) ** 2 - target) < 1.0e-10
    print(
        "Passed analytic bridge, unequal runs, seven targets, 20 perturbations, parent duplication, failure flags and log-domain checks"
    )


if __name__ == "__main__":
    examples()
