"""Verify the aggregate data and paired statistics. No external inputs or network."""

from functools import lru_cache
from math import log10
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest

from orbit_checks import self_test


ROOT = Path(__file__).resolve().parent
NAMES = ("coverage", "rv", "errors", "channels", "seven", "late_sky",
         "roots", "numerics", "rivals", "nine", "stability", "warnings", "more_rv", "photocentre", "resolution")


def tables():
    return {k: pd.read_csv(ROOT / "results" / (k + ".csv"), float_precision="round_trip")
            for k in NAMES}


def select(data, **terms):
    keep = np.ones(len(data), bool)
    for key, value in terms.items():
        keep &= data[key].eq(value).to_numpy()
    found = data[keep]
    if len(found) != 1:
        raise ValueError(f"Expected one row matching {terms}, found {len(found)}")
    return found.iloc[0]


@lru_cache(None)
def paired(n, gains, losses):
    """Reproduce the paired star bootstrap from discordances and sample size."""
    assert n > 0 and 0 <= gains <= n and 0 <= losses <= n - gains
    rng = np.random.default_rng([927155, n, gains, losses])
    draws = rng.multinomial(n, [gains/n, losses/n, (n-gains-losses)/n], size=20_000)
    lo, hi = np.quantile((draws[:, 0] - draws[:, 1])/n, [0.025, 0.975])
    p = binomtest(gains, gains + losses).pvalue if gains + losses else 1.0
    return (gains-losses)/n, lo, hi, p


@lru_cache(None)
def log_tail(a, b):
    """Check the exact two-sided equal-probability tail with integer arithmetic."""
    n, cut = int(a+b), int(min(a, b))
    coefficient = total = 1
    for k in range(1, cut + 1):
        coefficient = coefficient * (n-k+1) // k
        total += coefficient
    return min(0., log10(2*total) - n*log10(2))


def probability(value, logged, wins, losses, expected):
    np.testing.assert_allclose(logged, log_tail(wins, losses), atol=2e-10, rtol=2e-12)
    if np.isnan(value):
        assert logged < log10(np.finfo(float).tiny)
    else:
        assert 0 < value <= 1
        np.testing.assert_allclose(value, expected, atol=0, rtol=2e-10)


def contrasts(x):
    for r in x.itertuples():
        n, wins, lost = int(r.n), int(r.gains), int(r.losses)
        assert (n, wins, lost) == (r.n, r.gains, r.losses)
        assert r.after-r.before == wins-lost
        assert 0 <= r.before-lost == r.after-wins and r.before+wins <= n
        stats = paired(n, wins, lost)
        np.testing.assert_allclose([r.gain, r.lo, r.hi], stats[:3], rtol=2e-10, atol=1e-14)
        probability(r.p, r.log10_p, wins, lost, stats[-1])
    return len(x)


def verify():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    self_test()
    data = tables()
    expected = dict(coverage=4, rv=288, errors=40, channels=6, seven=2,
                    late_sky=4, roots=6, numerics=4, nine=8, stability=20, warnings=16, photocentre=12)
    for name, table in data.items():
        assert set(table.cohort) == {"extension", "earlier"}
        assert not table.duplicated().any()
        if name in expected:
            assert len(table) == expected[name], name
    assert len(data["resolution"]) == 36
    n_tests = sum(contrasts(data[k]) for k in ("rv", "channels", "late_sky", "rivals", "more_rv", "resolution"))
    cov = data["coverage"]
    assert cov.roster.sum() == 7193 and cov.trained.sum() == 6312
    assert (cov.roster == cov.trained + cov.excluded).all()
    assert (cov.joint <= cov[["rv", "sky"]].min(axis=1)).all()
    assert (cov.common <= cov[["middle", "final"]].min(axis=1)).all()
    for key in ("errors", "more_rv"):
        for r in data[key].itertuples():
            assert 0 <= r.mae_win + r.mae_loss <= r.mae_n
            n = int(r.mae_win + r.mae_loss)
            p = binomtest(int(r.mae_win), n).pvalue if n else 1.0
            probability(r.mae_sign_p, r.log10_mae_sign_p, r.mae_win, r.mae_loss, p)
    for r in data["rv"].itertuples():
        x = select(cov, cohort=r.cohort, degree=r.degree)
        key = {"later": "rv", "middle": "middle", "final": "final"}.get(r.window, "common")
        assert r.n == x[key]
        if r.window == "both":
            for segment in ("middle_common", "final_common"):
                y = select(data["rv"], cohort=r.cohort, degree=r.degree, first=r.first,
                           second=r.second, window=segment, threshold=r.threshold)
                assert r.before <= y.before and r.after <= y.after
    for r in data["roots"].itertuples():
        assert r.saved == r.matches + r.old_only
        assert r.found == r.matches + r.new_only
        assert r.trained == select(cov, cohort=r.cohort, degree=r.degree).trained
        assert r.changed15 <= r.trained and r.changed30 <= r.trained
    for cohort in ("extension", "earlier"):
        seven = select(data["seven"], cohort=cohort)
        c7, c9 = [select(cov, degree=k, cohort=cohort) for k in (7, 9)]
        assert seven.trained == c7.trained and seven.tested == c7.joint
        assert (seven.tested >= seven.any_fixed >= seven.returned >= seven.every_fixed >=
                seven.fixed_and_period >= seven.angular >= seven.expanded >= seven.pair30 >=
                seven.pair35 >= seven.pair45)
        assert seven.period_budget1 >= seven.fixed_and_period >= seven.period_budget25
        assert seven.expanded >= seven.scale5 >= seven.scale10 >= seven.scale20
        assert seven.same_rv30 <= seven.pair30 and seven.conservative45 <= seven.pair45
        for channel in ("rv", "sky", "joint"):
            x = select(data["channels"], cohort=cohort, channel=channel)
            assert x.n7 == c7[channel] and x.n == c9[channel]
            if channel != "rv":
                assert x.all_masked <= x.before <= x.any_masked <= x.n
        for k, before in [(7, "rv"), (9, "masked")]:
            r = select(data["rv"], degree=k, first=before, second="tied",
                       cohort=cohort, window="later", threshold="primary")
            channel = select(data["channels"], cohort=cohort, channel="rv")
            assert r.after == (channel.pass7 if k == 7 else channel.after)
        for method in ("fixed", "coarse", "all", "free", "recentered", "diameter"):
            table = data["rivals"]
            sub = table[(table.cohort == cohort) & (table.subset == "all")
                        & (table.budget == 9) & (table.method == method)]
            p, q = [select(sub, target=k) for k in ("p15", "p30")]
            assert p.n == q.n == c9.trained
            assert p.before >= q.before and p.after >= q.after
        for target in ("p15", "p30", "period"):
            rows = [select(data["rivals"], cohort=cohort, subset="all", method="all",
                           budget=k, target=target) for k in (1, 9, 25)]
            assert all(a.before <= b.before and a.after <= b.after for a, b in zip(rows, rows[1:]))
            w = select(data["warnings"], cohort=cohort, subset="all", target=target)
            assert w.warned == rows[1].after and w.clear + w.warned == c9.trained
        nine = select(data["nine"], cohort=cohort, rule="joint128")
        channel = select(data["channels"], cohort=cohort, channel="joint")
        assert nine.eligible == c9.joint and nine.nominal == channel.after
        assert seven.returned == channel.pass7
        for degree, x in [(7, seven), (9, nine)]:
            for rule, col in [("point", "returned" if degree == 7 else "nominal"),
                              ("all", "every_fixed" if degree == 7 else "all_pass"),
                              ("any", "any_fixed" if degree == 7 else "any_pass")]:
                kw = dict(cohort=cohort, degree=degree, rule=rule)
                a = select(data["resolution"], first="coarse", second="equal", **kw)
                b = select(data["resolution"], first="equal", second="fine", **kw)
                c = select(data["resolution"], first="coarse", second="fine", **kw)
                assert a.n == b.n == c.n == (c7.joint if degree == 7 else c9.joint)
                assert a.before == c.before == x[col] and a.after == b.before
                assert b.after == c.after and b.losses == 0
        for r in data["nine"].query("cohort == @cohort").itertuples():
            assert r.all_pass <= r.nominal <= r.any_pass <= r.eligible
            assert r.p15_fit + r.period_fit - r.both_rivals + r.no_rival == r.nominal
            for key in ("p15", "p30", "period", "fixed_p15"):
                assert (getattr(r, key+"_all") <= getattr(r, key+"_pass")
                        <= getattr(r, key+"_fit") <= r.nominal)
        for subset in ("all", "strict"):
            cuts = data["stability"].query("cohort == @cohort and subset == @subset")
            total = select(cuts, category="all")
            narrow = select(cuts, category="neither")
            scale = data["photocentre"].query("cohort == @cohort and subset == @subset")
            previous = 0
            for eta in (1., .95, .80):
                s = select(scale, minimum_eta=eta)
                assert (s.trained, s.eligible, s.returned) == (narrow.trained, narrow.later, narrow.joint)
                assert s.outside+s.recentered+s.survives == s.trained
                assert previous <= s.rival <= s.trained
                assert s.passing_pair_grids <= s.passing_pair <= min(s.returned, s.rival)
                assert s.pass_new_scale_only <= s.passing_pair
                assert s.pass_and_survives <= min(s.survives, s.returned)
                assert s.new_scale_only <= s.changed <= s.rival
                if eta == 1:
                    assert s.changed == s.pass_new_scale_only == 0
                previous = s.rival
            rest = cuts[cuts.category != "all"]
            for col in ("trained", "later", "joint", "period_move", "pole_move", "wide_move",
                        "either_move", "neither_move", "unchanged_joint", "final", "short_final",
                        "long_final"):
                assert rest[col].sum() == total[col]
            if subset == "all":
                assert total.trained == c9.trained and total.joint == nine.nominal
                assert total.final == c9.final
                for r in data["warnings"].query("cohort == @cohort and subset == @subset").itertuples():
                    k = dict(p15="pole_move", p30="wide_move", period="period_move", either="either_move")
                    assert r.warned_change + r.clear_change == total[k[r.target]]
        for r in data["more_rv"].query("cohort == @cohort").itertuples():
            a = select(data["stability"], cohort=cohort, subset=r.subset, category=r.category)
            assert (a.final, a.short_final, a.long_final) == (r.n, r.before, r.after)
    print(f"Verified {len(data)} aggregate tables and {n_tests} paired contrasts.")
    print("Synthetic orbit checks and cross-table denominators passed.")


if __name__ == "__main__":
    verify()
