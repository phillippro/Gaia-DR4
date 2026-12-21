import glob, numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import maximum_filter


def load(f):
    h = fits.open(f)
    d = h["SCI"].data
    w = WCS(h["SCI"].header, h)
    t = (h[0].header["EXPSTART"] - 51544.5) / 365.25 - 17.5
    ra = np.array([45.46226336898842, 45.46080125055474, 45.46065967417583])
    de = np.array([-16.594644123422526, -16.593246026492707, -16.59309864833763])
    xy = np.array(
        w.all_world2pix(
            ra + t * (-370.77) / 3.6e6 / 0.95835, de + t * (-267.05) / 3.6e6, 0
        )
    ).T
    return h, d, w, t, xy


if __name__ == "__main__":
    for f in sorted(glob.glob("*fits")):
        try:
            h, d, w, t, xy = load(f)
            print(f, d.shape, xy.round(1).ravel(), h[0].header.get("FILTER"), end=" ")
            im = np.nan_to_num(d, nan=-100)
            y, x = np.where((maximum_filter(im, 7) == im) & (im > 0))
            k = im[y, x].argsort()[-5:]
            print(
                list(
                    zip(x[k].tolist(), y[k].tolist(), im[y[k], x[k]].round(1).tolist())
                )
            )
        except Exception as e:
            print(e)
