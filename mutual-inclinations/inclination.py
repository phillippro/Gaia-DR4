"""Geometry and one-sided variance-test planning. All angles in degrees."""
import numpy as np
from scipy.stats import f


def mutual(inner, outer, node_difference):
    """Angle between directed poles for specified inclinations and node offset."""
    a, b, d = map(np.deg2rad, (inner, outer, node_difference))
    dot = np.cos(a)*np.cos(b) + np.sin(a)*np.sin(b)*np.cos(d)
    return np.rad2deg(np.arccos(np.clip(dot, -1, 1)))


def power(n_small, n_giant, small=18, giant=7, error=5, alpha=.05):
    """Known zero means, independent Gaussian offsets and common noise."""
    ratio = (giant**2 + error**2) / (small**2 + error**2)
    threshold = f.isf(alpha, n_small, n_giant)
    return f.sf(threshold * ratio, n_small, n_giant)


def required(giant, error):
    for n in range(2, 10001):
        if power(n, n, giant=giant, error=error) >= .8:
            return n
    raise ValueError("Power below 80% through 10000 per group")


if __name__ == "__main__":
    print("giant_deg,n_per_group_exact,n_per_group_5deg,power_12_7_5deg")
    for width in (7, 10, 12, 15):
        print(width, required(width, 0), required(width, 5),
              round(power(12, 7, giant=width), 4), sep=",")
