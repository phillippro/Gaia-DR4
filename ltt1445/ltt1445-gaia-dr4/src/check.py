"""Smoke test for transit counts, epoch grouping and reference residuals."""

import sys

sys.argv.append("main")
import fit
import numpy as np

q = np.load("mainmap.npy")
r, image, offset = fit.pred(q)
assert np.bincount(fit.i).tolist() == [76, 92, 81]
assert image.shape == (6, 4) and np.isfinite(image).all()
assert len(fit.data) == 13
rms = np.std(r[fit.i == 0])
assert 0.060 < rms < 0.070, rms
print(f"Passed. A residual RMS = {rms:.5f} mas")
