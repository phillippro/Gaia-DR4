"""Optional provenance check of the data region in Huang et al. (2025), Fig. 6a.

This script validates an interpretation of the published plot only. It does
not recover the authors' fit inputs, row weights, errors or covariance. No
image content is distributed. Never use this figure as velocity input.
"""
import argparse
from hashlib import sha256
import subprocess

import numpy as np
from scipy.spatial import cKDTree
from lineage import match_releases
from observations import b, OUT, ROOT

URL = "https://arxiv.org/pdf/2503.17090v1"
FILE = ROOT / "work/checks/huang2025.pdf"


JOURNAL = ROOT / "work/checks/published.pdf"
JOURNAL_URL = "https://iopscience.iop.org/article/10.3847/1538-4357/adc444/pdf"


def publication_check(path):
    """Check the version of record separately. No orbit is inferred here."""
    import fitz
    import re

    with fitz.open(path) as pdf:
        if len(pdf) != 13 or "adc444" not in pdf.metadata["subject"]:
            raise ValueError("wrong ApJ paper")
        text = re.sub(r"\s+", " ", pdf[6].get_text())
        if "233 precise RV" not in text or not re.search(r"821\s*.\s*27", text):
            raise ValueError("review the journal text")
        page = pdf[8]
        (ref,) = [g[0] for g in page.get_images() if g[2:4] == (1214, 556)]
        pix = fitz.Pixmap(pdf, ref)
        image = np.frombuffer(pix.samples, dtype=np.uint8).reshape(556, 1214, 3)
    x = np.polyfit(np.arange(0, 900, 100), [67.5, 130, 193, 256, 319, 382, 444.5, 507.5, 570.5], 1)
    y = np.polyfit([100, 50, 0, -50], [63, 131.5, 199.5, 267.5], 1)
    s, z, _, _, _ = match_releases()
    coords = []
    for u in (z, s):
        q = np.c_[np.polyval(x, u[:, 0] - 2452200), np.polyval(y, u[:, 1] - 42500)]
        coords.append(q[(q[:, 0] > 56) & (q[:, 0] < 602)])
    pts = np.vstack(coords)
    i, j = np.rint(pts).astype(int).T
    color = image[j, i].astype(int)
    # At 200 dpi the points are only about six pixels across.
    red = (color[:, 0] > 155) & (color[:, 1] < 90) & (color[:, 2] < 90)
    info = dict(
        doi="10.3847/1538-4357/adc444",
        sha256=sha256(path.read_bytes()).hexdigest(),
        text_page=7,
        figure_page=9,
        figure="6a",
        n_centres=len(pts),
        red_centres=int(red.sum()),
        min_red_excess=int(np.min(color[:, 0] - np.maximum(color[:, 1], color[:, 2]))),
    )
    print(info)
    b.save_json(OUT / "published_audit.json", info)


def read_panel(path=FILE):
    import fitz

    with fitz.open(path) as pdf:
        if len(pdf) != 18 or "2503.17090v1" not in pdf[0].get_text():
            raise ValueError("expected Huang et al., arXiv:2503.17090v1")
        page = pdf[9]
        if "HD 41004" not in page.get_text():
            raise ValueError("review page selection")
        # Lower-left embedded raster, including the residual panel.
        refs = [
            g[0]
            for g in page.get_images()
            if g[2:4] == (3022, 2720)
            and any(r.x0 < 100 and r.y0 > 400 for r in page.get_image_rects(g[0]))
        ]
        if len(refs) != 1:
            raise ValueError("expected one left panel")
        pix = fitz.Pixmap(pdf, refs[0])
        a = np.frombuffer(pix.samples, dtype=np.uint8).reshape(2720, 3022, 3)
    return a


def measure(a, source=FILE):
    s, z, _, _, _ = match_releases()

    def transform(rows):
        # Pixel centres of visible tick marks in the published raster,
        # from the panel axes, without optimizing against the RV positions. Coordinates from top left.
        p = np.polyfit(np.arange(9) * 100, [336, 650, 966, 1282, 1596, 1912, 2226.5, 2542, 2858], 1)
        q = np.polyfit([100, 50, 0, -50], [316, 653, 989.5, 1325.5], 1)
        return np.c_[np.polyval(p, rows[:, 0] - 2452200.0), np.polyval(q, rows[:, 1] - 42500.0)]

    r = (a[:, :, 0] > 175) & (a[:, :, 1] < 50) & (a[:, :, 2] < 50)
    r[1646:] = False
    r[:350, 2200:] = False  # legend
    y, x = np.nonzero(r)
    dots = np.column_stack([x, y])
    pts = [transform(u) for u in (z, s)]
    for pos in pts:
        if pos[0, 0] >= 282 or not np.all((pos[1:, 0] > 282) & (pos[1:, 0] < 3013)):
            raise ValueError("visible date set changed")
    pts = [x[1:] for x in pts]
    nearest = [cKDTree(c).query(dots)[0] for c in pts]
    cover = []
    for i, (name, c, dist) in enumerate(
        zip(
            ["Zucker04", "Santos02", "both"],
            pts + [np.vstack(pts)],
            nearest + [np.minimum(*nearest)],
        )
    ):
        ci = np.rint(c).astype(int)
        other = cKDTree(pts[1 - i]).query(c)[0] if i < 2 else np.zeros(len(c))
        cover.append(
            dict(
                release=name,
                n_centres=len(c),
                red_centres=int(r[ci[:, 1], ci[:, 0]].sum()),
                isolated_from_other_32px=int(sum(other > 32)) if i < 2 else None,
                **{f"covered_{radius}px": np.mean(dist <= radius) for radius in (14, 16, 18)},
            )
        )
    info = dict(
        arxiv="2503.17090v1",
        page=10,
        figure="6a",
        sha256=sha256(source.read_bytes()).hexdigest(),
        pixels=int(len(x)),
        plotted_markers=cover,
    )
    b.save_json(OUT / "figure_audit.json", info)
    print(info)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fetch", action="store_true", help="fetch the public arXiv and journal PDFs if missing"
    )
    args = parser.parse_args()
    if not JOURNAL.exists() and args.fetch:
        JOURNAL.parent.mkdir(parents=True, exist_ok=True)
        dest = JOURNAL.with_suffix(".part")
        subprocess.run(
            [
                "curl",
                "-fsSL",
                "--retry",
                "2",
                "--max-time",
                "240",
                "--max-filesize",
                "30000000",
                "-o",
                str(dest),
                JOURNAL_URL,
            ],
            check=True,
        )
        publication_check(dest)
        dest.replace(JOURNAL)
    elif JOURNAL.exists():
        publication_check(JOURNAL)
    if not FILE.exists() and args.fetch:
        FILE.parent.mkdir(parents=True, exist_ok=True)
        dest = FILE.with_suffix(".part")
        subprocess.run(
            [
                "curl",
                "-fsSL",
                "--retry",
                "2",
                "--max-time",
                "240",
                "--max-filesize",
                "30000000",
                "-o",
                str(dest),
                URL,
            ],
            check=True,
        )
        measure(read_panel(dest), dest)
        dest.replace(FILE)
    else:
        measure(read_panel())
