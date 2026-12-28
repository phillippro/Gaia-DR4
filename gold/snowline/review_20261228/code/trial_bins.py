"""Sufficient categorical outcomes for the three published windows, in log10(a/R)."""
import numpy as np

# Integer millidex makes the list of supported edges unambiguous.
EDGES = np.array([-300, -285, -225, -100, -95, -75, 75, 95, 100, 225, 285, 300])


def encode(values):
    """Use [left, right) cells, including underflow and overflow."""
    return np.searchsorted(EDGES / 1000, values, side="right")


def window_code(codes, half_width, edge):
    """Map a stored fine cell to the left/centre/right windows or -1."""
    edges = np.array([-edge, -half_width, half_width, edge]) * 1000
    ix = np.searchsorted(EDGES, np.rint(edges))
    if np.any(ix >= len(EDGES)) or not np.allclose(
        EDGES[ix], edges, atol=1e-9, rtol=0
    ) or not 0 < half_width < edge:
        raise ValueError("Window not in the published edge grid. Rebuild the trial cells.")
    if np.any((codes < 0) | (codes > len(EDGES))):
        raise ValueError("Invalid or missing trial code")
    b = np.searchsorted(ix + 1, codes, side="right") - 1
    return np.where((b < 0) | (b > 2), -1, b)


def compress(d, stars, b3, path):
    """Reduce each in-domain CLS trial to one categorical record without tuning on outcomes."""
    import gzip
    import pandas as pd
    import io

    names = b3.host.str.lower().str.replace("^hd", "", regex=True)
    m_b = d.name.map(pd.Series(b3.Ms3.values, index=names))
    m_c = d.name.map(stars.set_index("name").mass_c)
    assert m_c.notna().all()
    selected = b3.best.eq("CLS") & b3.Ms3.between(.6, 1.2)
    assert m_b[d.name.isin(names[selected])].notna().all()
    y_cls = np.log10(d.inj_au / (2.7 * m_c))
    y_b = np.log10(d.inj_au / (2.7 * m_b))
    mapped = d.recovered & d.rec_mass.between(.3, 13, inclusive="left") & d.rec_au.between(1, 10, inclusive="left")
    y_fit = np.log10(d.rec_au.where(mapped) / (2.7 * m_b))
    f = pd.DataFrame({
        "name": d.name,
        "mass_band": np.searchsorted([1., 3.], d.inj_mass, side="right"),
        "abin": np.where(d.inj_au < 1., -1, np.minimum(9, np.floor(np.log10(d.inj_au)*10))).astype(int),
        "cls_cell": encode(y_cls),
        "b_cell": np.where(m_b.notna() & d.name.isin(names[selected]), encode(y_b), -1),
        "recovered": d.recovered,
        "p5": d.p5,
        "mapped": mapped,
        "mclass": mapped & d.rec_mass.ge(3).eq(d.inj_mass.ge(3)),
        "keep_center": mapped & y_fit.ge(-.075) & y_fit.lt(.075) & d.name.isin(names[selected]),
    })
    for h, e in [(.075,.225),(.075,.3),(.095,.285),(.1,.3)]:
        for col, y in [("cls_cell", y_cls), ("b_cell", y_b)]:
            ok = f[col].ge(0)
            real = np.searchsorted([-e,-h,h,e], y[ok], side="right") - 1
            real = np.where((real < 0) | (real > 2), -1, real)
            assert np.array_equal(window_code(f.loc[ok,col].values,h,e), real)
    assert len(f) == 100296
    with path.open("wb") as buf, gzip.GzipFile(filename="",mode="wb",fileobj=buf,mtime=0) as z:
        with io.TextIOWrapper(z,encoding="utf-8",newline="") as t:
            f.to_csv(t,index=False)
