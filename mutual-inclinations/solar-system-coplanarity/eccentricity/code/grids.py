"""Read the precomputed, unnormalised likelihood grids for one host sample."""
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from orbits import IN, SHAPE, Bank, roster


def reference():
    return json.loads((IN / "reference.json").read_text(encoding="utf-8"))


def load(sample):
    expected = reference()["samples"][sample]
    rows = roster(sample)
    if list(rows.host) != expected["hosts"] or not rows.host.is_unique:
        raise ValueError(f"Unexpected host order or membership in {sample}")
    if not (rows.states == 64).all() or not rows.orbit.is_unique:
        raise ValueError("Expected a distinct 64-state solution per host")

    nx, _, ns = SHAPE
    # Both angular families, angular-scale knots, eccentricity knots,
    # three eccentricity components and one column per star.
    values = np.empty((2, ns, nx, 3, len(rows)), dtype=np.float64)
    for row in rows.itertuples():
        if Path(row.orbit).name != row.orbit:
            raise ValueError(f"Invalid grid path for {row.host}")
        with np.load(IN / "grids" / row.orbit, allow_pickle=False) as f:
            if f.files != ["values"]:
                raise ValueError(f"Unexpected contents for {row.host}")
            a = f["values"]
        if a.shape != values.shape[:-1] or a.dtype != np.dtype("<f8"):
            raise ValueError(f"Invalid grid layout for {row.host}")
        if not np.isfinite(a).all():
            raise ValueError(f"Nonfinite grid for {row.host}")
        # Signed cubic interpolation coefficients must be preserved.
        values[..., row.Index] = a

    digest = sha256(values.astype("<f8", copy=False)).hexdigest()
    if digest != expected["cube_sha256"]:
        raise ValueError(f"Likelihood grid does not match the original fit for {sample}")
    return Bank(values, rows)
