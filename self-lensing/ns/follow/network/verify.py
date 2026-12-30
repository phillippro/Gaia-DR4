"""Cross-check finite exposures and OU innovations against independent dense GLS."""

import sys
import numpy as np
import pandas as pd
from campaign import D, call, bank_for

sys.path.insert(0, str(D.parent / "tianyu"))
from power import inject, whiten


def check():
    for tag, n, d, white, red in [
        ("N", 100, 73, 2000.0, 300.0),
        ("S", 140, 202, 2652.0, 380.0),
    ]:
        bank = bank_for(tag, "base")
        cfg = np.array(
            [[-n * 1.5, n, 7, d, 0.7, 0.6, 800, 45, 6, white, red, 0.9, 0, 1]], float
        )
        y = call(0, 347, cfg, bank)[0]
        t = -n * 1.5 + 3 * np.arange(n)
        t = np.delete(t, np.s_[45:51])
        edges = np.c_[t - 1.5, t + 1.5]
        W = whiten(t, white / np.sqrt(3), red)
        B = (
            inject(
                bank[:, 0],
                edges,
                bank[:, 1],
                np.full(len(bank), 0.5),
                np.full(len(bank), 0.56),
                np.full(len(bank), 900.0),
            )
            @ W
        )
        v = (
            inject(
                np.array([7.0]),
                edges,
                np.array([float(d)]),
                np.array([0.7]),
                np.array([0.6]),
                np.array([720.0]),
            )
            @ W
        )
        np.testing.assert_allclose(y[0], (B * B).sum(1), rtol=1e-5)
        np.testing.assert_allclose(y[1], (B @ v.T).ravel(), atol=1e-5)
    a = pd.read_csv(D / "recovery.csv")
    r = a.query(
        "mode=='base' and signal=='physical' and omit=='none' and order=='fixed'"
    )
    f = r.groupby("target").tail(1).set_index("target")
    assert list(f.budget) == [15, 5] and f.global_null_fpr.sum() < 0.01
    assert (r.query("budget==1").n_repeat == 0).all()
    assert (a.p_repeat <= a.p_timed).all() and (a.n_inj == 2 * a.n_orbits).all()
    l = pd.read_csv(D / "limits.csv").query("mode=='base'").set_index("target")
    assert (l.upper_two_votes > f.p_repeat).all() and (
        l.upper_any_template < 0.90
    ).all()
    strong = pd.read_csv(D / "large_signal_subsets.csv")
    assert len(strong) == 31 and strong.query("lo95>=.90").n_cycles.min() == 3
    book = pd.read_csv(D / "Gaia_SL_Network_2027.csv")
    assert (book.p_request >= book.p_request_and_open).all()
    assert book.groupby("TIC").cycle.nunique().sum() == 20
    assert (
        pd.to_datetime(book.visible_end_UTC) > pd.to_datetime(book.visible_start_UTC)
    ).all()
    print("Dense GLS cross-check, false alarms, campaign limits and calendar passed.")


if __name__ == "__main__":
    check()
