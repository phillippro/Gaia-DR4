"""Cross-match the published CORALIE reductions without stacking spectra."""
import numpy as np
from observations import b, pairs, ipac, INPUT, RVFILES, OUT


def earlier(version):
    return [
        ipac(INPUT / f.replace("RVC_003", "RVC_" + version), star, version)
        for star, f in zip("AB", RVFILES)
    ]


def match_releases():
    s, s_copy = earlier("001")
    a03, b03 = earlier("002")
    a, b04 = earlier("003")
    # Check the archive values themselves, including errors, without rounding.
    for left, right in ((s, s_copy), (a03, a[: len(a03)]), (b03, b04[: len(b03)])):
        if not np.array_equal(left, right):
            raise ValueError("revisit the overlap of published products")
    if not np.array_equal(a[:, 0], b04[:, 0]):
        raise ValueError("wrong pairing")
    # The 2003 article establishes common spectra. The two time fields are
    # labelled differently, so use these differences only to check row identity.
    idx, seconds = pairs.match(s[:, 0], a[:, 0], tolerance=480.0)
    if not np.array_equal(idx, np.arange(len(s))):
        raise ValueError("check cross-match")
    return s, a, b04, idx, seconds


def audit():
    s, a, b04, idx, sec = match_releases()
    n = len(s)
    dt = 86400 * (s[:, 0] - a[idx, 0])
    distance = 86400 * abs(s[:, 0, None] - a[None, :, 0])
    second = np.partition(distance, 1, axis=1)[:, 1]
    y = s[:, 1] - a[idx, 1]
    x = b04[idx, 1] / 1.0e3
    X = np.stack([np.ones(n), x - x.mean()], axis=1)
    nights = np.floor(a[idx, 0])
    slopes = np.linalg.lstsq(X, y, rcond=None)[0]
    rms = [pairs.rms(y - pairs.predict_by_night(X[:, :k], y, nights)) for k in (1, 2)]
    # Use one row per published Santos datum to make the joins auditable.
    table = [
        dict(
            santos_row=i + 1,
            zucker04_row=int(j + 1),
            dt_sec=dt[i],
            closest_sec=sec[i],
            next_sec=second[i],
            v_blend_minus_A_mps=y[i],
            B_minus_mean_kms=x[i] - x.mean(),
            in_plot=int(i > 0),
        )
        for i, j in enumerate(idx)
    ]
    b.write_table(OUT / "row_matches.tsv", table)
    # The first observation in each table predates the visible time range.
    cuts = [np.where(z[:, 0] >= 2452200)[0] for z in (a, s)]
    if not all(np.array_equal(u, np.arange(1, len(u) + 1)) for u in cuts):
        raise ValueError("check plot coverage")
    info = dict(
        n04=len(a),
        n03_identical_both=103,
        n02_spectra=n,
        santos_duplicated_under_A_and_B=True,
        under_1s=int(sum(sec < 1)),
        maximum_seconds=max(sec),
        min_second_seconds=min(second),
        unique_spectra=len(a),
        plotted_candidate_rows=sum(map(len, cuts)),
        plotted_candidate_spectra=len(cuts[0]),
        min_jd_in_plot=a[1, 0],
        n_integer_JD=len(np.unique(nights)),
        offset_mps=slopes[0],
        slope_mps_per_kms=slopes[1],
        correlation=np.corrcoef(x, y)[0, 1],
        offset_held_rms_mps=rms[0],
        with_B_held_rms_mps=rms[1],
    )
    b.save_json(OUT / "lineage.json", info)
    print(info)


if __name__ == "__main__":
    audit()
