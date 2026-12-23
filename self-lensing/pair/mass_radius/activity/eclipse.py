"""Reuse the original pulse pixel metric on opposite conjunctions to test amplitude calibration."""

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import null_space
from scipy.stats import median_abs_deviation as mad
from bridge import stamps, pair, here, event, prepare, train


def metrics(a, data, ref):
    yield "original", data["W"]
    # Exclude both orbital events from the training set for this comparison.
    images = []
    for ct in np.arange(a.t[0], a.t[-1], a.h * 0.5):
        if (
            min(
                abs((ct - c + 0.5 * ref.P) % ref.P - 0.5 * ref.P)
                for c in [ref.tc, ref.occ]
            )
            < 0.25
        ):
            continue
        window, _ = event(a, ct)
        if window is None:
            continue
        j, w, _ = window
        images.append(w @ a.f[j])
    Q = null_space(np.c_[np.ones(49), a.x - 3, a.y - 3].T)
    resid = np.asarray(images) @ Q
    resid -= np.median(resid, axis=0)
    bad = np.abs(resid / mad(resid, axis=0, scale="normal"))
    cov = np.cov(resid[np.percentile(bad, 85, axis=1) < 4], rowvar=False)
    for shrink in [0, 0.15, 0.35, 0.65, 1.0]:
        C = (1 - shrink) * cov + shrink * np.eye(len(cov)) * np.median(np.diag(cov))
        yield f"clean_{shrink}", Q @ np.linalg.inv(C) @ Q.T


def run(raw):
    ref = (
        pd.read_csv(pair / "results/posterior.csv")
        .query("model=='A1'")
        .set_index("parameter")
        .p50
    )
    observed = []
    checks = []
    # Use the same target PSF and pixel whitening as for the forward pulse.
    for a in stamps(raw):
        data = prepare(a)[2]
        if data is None:
            continue
        target = a.templates([0, 0])[0]
        m = target @ data["W"]
        m /= m @ target
        windows = []
        for cycle in np.unique(np.rint((a.t - ref.occ) / ref.P).astype(int)):
            evt, _ = event(a, ref.occ + ref.P * cycle)
            if evt is not None:
                windows.append(evt)
        if not windows:
            continue
        ids, w, _ = train(a, windows)
        xx = (a.t[ids] - ref.occ + 0.5 * ref.P) % ref.P - 0.5 * ref.P
        # Average a rectangular eclipse with the fitted center-to-limb width.
        hw = ref.D_occ_h / 48
        q = np.clip(
            (np.minimum(hw, xx + 0.5 * a.texp) - np.maximum(-hw, xx - 0.5 * a.texp))
            / a.texp,
            0,
            1,
        )
        exposure_response = w @ q
        difference = -(w @ a.f[ids]) / exposure_response
        depth = difference @ m
        aperture = -(w @ a.flux[ids]) * 1e6 / (a.dilution * exposure_response)
        # Propagate the changed number of frames through the tabulated null windows.
        _, front_w, _ = train(a, [event(a, c)[0] for c in data["centers"]])
        ratio = np.linalg.norm(w) / np.linalg.norm(front_w) / exposure_response
        sigma = mad(data["off"] @ m, scale="normal") * ratio
        for label, W in metrics(a, data, ref):
            filt = target @ W
            filt /= filt @ target
            sig = mad(data["off"] @ filt, scale="normal")
            checks.append(
                dict(
                    sector=a.s,
                    metric=label,
                    front=data["raw"] @ filt,
                    back=difference @ filt,
                    err_f=sig,
                    err_b=sig * ratio,
                )
            )
        observed.append(
            dict(
                sector=a.s,
                events=len(windows),
                response=exposure_response,
                occ_pixel_ppm=depth,
                occ_aperture_ppm=aperture,
                approx_scale_ppm=sigma,
            )
        )
    summary = []
    for label, group in pd.DataFrame(checks).groupby("metric", sort=False):
        iv_f = 1 / group.err_f**2
        iv_b = 1 / group.err_b**2
        summary.append(
            dict(
                metric=label,
                window_ppm=iv_f @ group.front / iv_f.sum(),
                front_scale=iv_f.sum() ** -0.5,
                eclipse_ppm=iv_b @ group.back / iv_b.sum(),
                back_scale=iv_b.sum() ** -0.5,
            )
        )
    test = pd.DataFrame(summary)
    test.to_csv(here / "whitening.csv", index=False, float_format="%.9g")
    print(test.round(3).to_string(index=False))
    d = pd.DataFrame(observed)
    iv = 1 / d.approx_scale_ppm**2
    w = iv / iv.sum()
    d.loc[len(d)] = [
        0,
        d.events.sum(),
        w @ d.response,
        w @ d.occ_pixel_ppm,
        w @ d.occ_aperture_ppm,
        1 / np.sqrt(iv.sum()),
    ]
    d.to_csv(here / "eclipse.csv", index=False, float_format="%.9g")
    print(d.round(3).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw", type=Path, default=pair / "pix3/raw")
    run(ap.parse_args().raw)
