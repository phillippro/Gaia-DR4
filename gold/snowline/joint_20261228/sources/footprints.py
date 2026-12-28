"""Independently check marker deblending with the numerical outlines of Fig. 1."""
from pathlib import Path
from itertools import combinations
import sys, csv, hashlib
from PIL import Image
import numpy as np


def check(source, components):
    assert hashlib.sha256(source.read_bytes()).hexdigest() == "d993b77d6efe782c275bcdb112b5122a96b852212b418bf75522a9dc41bd41c5"
    mask = np.asarray(Image.open(source))[:, :, 1] < 60
    with components.open() as f:
        markers = [(int(row["kind"]), int(row["x"]), int(row["y"])) for row in csv.DictReader(f)]
    templates = {}
    for i in (0, 122):
        kind, x, y = markers[i]
        templates[kind] = np.array(np.where(mask[y-20:y+21, x-20:x+21]))-20

    def fit(x0, y0, x1, y1, skip, n):
        inside = mask[y0:y1, x0:x1].copy()
        for i, (kind, x, y) in enumerate(markers):
            if i in skip or x < x0-20 or x > x1+20 or y < y0-20 or y > y1+20:
                continue
            dy, dx = templates[kind]
            xx, yy = x+dx-x0, y+dy-y0
            ok = (xx>=0) & (yy>=0) & (xx<x1-x0) & (yy<y1-y0)
            inside[yy[ok], xx[ok]] = False
        options = {}
        dy, dx = templates[0]
        for x in range(x0+17, x1-17):
            for y in range(y0+17, y1-17):
                if mask[y+dy, x+dx].all():
                    rem = inside.copy()
                    rem[y+dy-y0, x+dx-x0] = False
                    options[(x, y)] = rem
        ranked = sorted((np.logical_and.reduce([options[c] for c in pair]).sum(), pair)
                        for pair in combinations(sorted(options), n))
        print("Components", skip, "solutions by residual pixel count", ranked[:2])
        return ranked[0][1]

    assert fit(2202, 665, 2270, 723, [34], 2) == ((2239, 693), (2241, 696))
    assert fit(2219, 1171, 2291, 1231, [82, 84], 2) == ((2257, 1202), (2264, 1198))
    assert fit(2181, 1197, 2244, 1272, [85, 86], 1) == ((2213, 1240),)
    assert fit(1837, 1311, 1908, 1386, [100], 1) == ((1873, 1345),)


if __name__ == "__main__":
    check(*map(Path, sys.argv[1:]))
