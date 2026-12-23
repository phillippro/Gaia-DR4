"""Evaluate a fixed Gaia position in a returned local DECam image. Not an orbit constraint."""

from common import *
from astropy.io import fits
from astropy.wcs import WCS
from astropy.stats import sigma_clipped_stats
import hashlib


def run():
    a = pd.read_csv(O / "cutouts.csv")
    p = sel[(sel.source_id == -4168496208) & (sel.visit == 1)].iloc[0]
    out = []
    for row in a[a.status == "FITS"].drop_duplicates("obs_id").itertuples():
        src = O / (row.obs_id + ".fits")
        if not src.exists():
            src = C / "p2" / (row.obs_id + ".fits")
        assert hashlib.sha256(src.read_bytes()).hexdigest() == row.sha256
        with fits.open(src) as hd:
            h = next(q for q in hd if q.data is not None and q.data.ndim == 2)
            w = WCS(h.header)
            data = h.data.astype(float)
            x, y = w.all_world2pix([[p.ra, p.dec]], 0)[0]
            i, j = np.indices(data.shape)

            # Same radius on a 20-pixel grid. Includes sky fluctuations and unresolved sources.
            def aper(x0, y0):
                rr = np.hypot(j - y0, i - x0)
                m = rr < 4
                bg = sigma_clipped_stats(data[(rr > 6) & (rr <= 10)])[1]
                return np.sum(data[m] - bg)

            flux = aper(y, x)
            sky = [
                aper(y + 20 * b, x + 20 * c)
                for b in range(-4, 5)
                for c in range(-4, 5)
                if b or c
            ]
            median = np.nanmedian(sky)
            noise = 1.4826 * np.nanmedian(abs(sky - median))
            out.append(
                [
                    row.obs_id,
                    h.header.get("DATE-OBS"),
                    p.ra,
                    p.dec,
                    x,
                    y,
                    flux,
                    median,
                    noise,
                    (flux - median) / noise,
                ]
            )
    v = pd.DataFrame(
        out,
        columns="obs_id utc ra dec x0 y0 flux median_control mad_scale contrast".split(),
    )
    v.to_csv(R / "decam_diagnostic.csv", index=False)
    print(v.to_string(index=False))


if __name__ == "__main__":
    run()
