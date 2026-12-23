"""Table the extended-source lens with explicit masking in the image plane."""

from pathlib import Path
from time import perf_counter
import numpy as np
from scipy.special import ellipe, ellipk

here = Path(__file__).resolve().parent
d_grid = np.r_[
    np.arange(80) * 0.01,
    0.8 + np.arange(75) * 0.002,
    0.95 + np.arange(200) * 0.0005,
    1.05 + np.arange(75) * 0.002,
    1.2 + np.arange(81) * 0.01,
]
re_grid = np.arange(17) * 0.0025 + 0.01
k_grid = np.arange(193) / 64.0
K = 64


def ring(d, r):
    """Azimuthal averages of the three mu powers over a lens-centric ring."""
    a = np.maximum(0, 1 - (d - r) ** 2)
    b = 4 * d * r
    full = a >= b
    theta = np.where(
        full, np.pi, 2 * np.arcsin(np.sqrt(np.minimum(1, a / np.maximum(1e-40, b))))
    )
    m = np.minimum(a, b) / np.maximum(1e-40, np.maximum(a, b))
    e = ellipe(m)
    q = np.where(full, e, e - (1 - m) * ellipk(np.minimum(m, 1 - 1e-16)))
    j1 = 2 / np.pi * np.sqrt(np.maximum(a, b)) * q
    j2 = ((a - b / 2) * theta + b / 2 * np.sin(theta)) / np.pi
    # Outside the star a=0, including degenerate d=0 rings.
    return np.where(a[None, :, :] > 0, np.array([theta / np.pi, j1, j2]), 0.0)


def row(d, re, order=12):
    """Cumulative integrals split at source-limb contacts and both image cutoffs."""
    d = d[:, None]
    minor = np.r_[1 / k_grid[1 : K + 1] - k_grid[1 : K + 1]]
    major = k_grid[K + 1 :] - 1 / k_grid[K + 1 :]
    upper = (1 + d) / re
    lower = np.abs(1 - d) / re
    nodes = np.minimum(upper, np.r_[minor, major])
    # Add limb contacts and smooth extra subdivisions in the outer lens wings.
    extra = np.geomspace(0.2, 320, 65)
    bounds = np.c_[nodes, np.minimum(upper, extra), lower, upper]
    idx = bounds.argsort(axis=1)
    x1 = np.take_along_axis(bounds, idx, axis=1)
    x0 = np.c_[np.zeros(len(d)), x1[:, :-1]]
    pos = idx.argsort(axis=1)[:, : len(minor) + len(major)]
    v, w = np.polynomial.legendre.leggauss(order)
    # Quadratic endpoint flattening regularizes square-root limb singularities.
    v = (v + 1) * np.pi / 2
    w = w * np.pi / 4 * np.sin(v)
    v = (1 - np.cos(v)) / 2
    inner = np.zeros((3,) + x1.shape)
    blocked = np.zeros_like(inner)
    for t, z in zip(v, w):
        x = x0 + t * (x1 - x0)
        a = np.sqrt(x * x + 4)
        f = 2 / (a * (x * x + 2 + x * a))
        j = z * (x1 - x0) * ring(d, x * re)
        inner += f * j
        blocked += (x + f) * j
    acc = inner.cumsum(axis=-1)
    full = acc[:, :, -1:]
    less = np.take_along_axis(acc, pos[None, :, :K], axis=-1)
    more = np.take_along_axis(blocked.cumsum(axis=-1), pos[None, :, K:], axis=-1)
    return np.concatenate([2 * full, full + less, full - more], axis=-1).transpose(
        2, 1, 0
    )


def build(path=here / "grid.bin"):
    start = perf_counter()
    result = np.zeros((len(re_grid), len(k_grid), len(d_grid), 3), dtype="<f4")
    for i, re in enumerate(re_grid):
        result[i] = row(d_grid, re)
    assert np.isfinite(result).all()
    part = path.with_suffix(".tmp")
    with part.open("wb") as f:
        f.write(b"FINITE4A")
        result.tofile(f)
    part.replace(path)
    print(
        path,
        result.shape,
        path.stat().st_size,
        "bytes",
        round(perf_counter() - start, 2),
        "sec",
    )


if __name__ == "__main__":
    build()
