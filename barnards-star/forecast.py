"""GJ 699 circular-orbit scales and a synthetic along-scan example."""
import csv
import sys
import numpy as np


def scales(a, mass, star=0.16, distance=1.83):
    """Return years and microarcseconds for au, Earth masses, solar masses, pc."""
    if not all(np.isfinite(x) and x > 0 for x in (a, mass, star, distance)):
        raise ValueError("All physical inputs must be finite and positive")
    return (a**3 / star)**0.5, 3.00349 * mass * a / (star * distance)


def residual(signal, design):
    return signal - design @ np.linalg.lstsq(design, signal, rcond=None)[0]


def retained(a, seed=699, trials=500):
    """Median RMS fraction after removing position and proper motion only."""
    rng = np.random.default_rng(seed)
    t = np.sort(rng.uniform(-2.75, 2.75, (60, 1)))
    angle = rng.uniform(0, 2*np.pi, t.shape)
    c, s = np.cos(angle), np.sin(angle)
    design = np.hstack((c, s, c*t, s*t))
    node, phase = rng.uniform(0, 2*np.pi, (2, trials))
    cos_i = rng.uniform(-1, 1, trials)
    arg = 2*np.pi*t/scales(a, 1)[0] + phase
    al = np.cos(angle-node)*np.cos(arg) + np.sin(angle-node)*cos_i*np.sin(arg)
    norm = np.linalg.norm
    return np.median(norm(residual(al, design), axis=0) / norm(al, axis=0))


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    masses = (1, 5, 10, 17)
    writer.writerow(["au", "years", *[f"uas_{m}Me" for m in masses], "toy_rms_fraction"])
    for a in (0.5, 1, 2, 3, 5, 10):
        # Preserve the rounded coefficient used in the PDF.
        writer.writerow([a, round(scales(a, 1)[0], 2),
                         *[round(10.26*a*m, 1) for m in masses], round(retained(a), 5)])
