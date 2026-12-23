"""Search registered 7x7 pixel difference images at the two fixed published ephemerides.

Run after pixels.py. Controls preserve within-sector orbital spacings. This is
a timing-conditional validation, not a discovery significance, not an all-sky FAP.
"""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import argparse

import numpy as np
import pandas as pd
from scipy.stats import median_abs_deviation as mad

from difference import OUT, all_stamps


def probability(a, x):
    return (1 + int(np.sum(a >= x))) / (len(a) + 1)


def qscore(a):
    return np.maximum(a, 0) ** 2


def scores(z, num, den):
    return z @ num.T / np.sqrt(den)


def max_positions(z, axis):
    """Local quadratic interpolation of a sky grid, clipped at its boundary."""
    n = len(axis)
    values = np.atleast_2d(z)
    iy, ix = np.divmod(values.argmax(1), n)

    def interp(k, d):
        m = values.argmax(1)
        row = np.arange(len(m))
        center = values[row, m]
        lo = values[row, (m - d).clip(0, values.shape[1] - 1)]
        hi = values[row, (m + d).clip(0, values.shape[1] - 1)]
        delta = 0.5 * (lo - hi) / np.minimum(hi + lo - 2 * center, -1e-10)
        return axis[k] + np.where(
            (k > 0) & (k < n - 1), np.clip(delta, -0.5, 0.5) * (axis[1] - axis[0]), 0
        )

    return np.column_stack([interp(ix, 1), interp(iy, n)])


def replay(sec, T, amp, extent=None):
    """Explicit injections in native cadence pixels, before continuum subtraction."""
    a = sec["a"]
    rows = []
    for ii, w, p in sec["packed"][:extent]:
        injected = a.f[ii] + p[:, None] * (T * amp)[None, :]
        rows.append(w @ injected)
    raw = np.asarray(rows)
    linear = sec["off"][: len(raw)] + np.outer(sec["response"][: len(raw)] * amp, T)
    err = np.max(abs(raw - linear))
    if err > 2e-7:
        raise ValueError("raw injection check failed")
    return raw, err


class Search:
    def __init__(self, key, sectors, seed, n_null, n_inj):
        self.key = key
        self.sectors = sectors
        self.n_null = n_null
        self.n_inj = n_inj
        rng = np.random.default_rng(seed)
        self.rng = rng
        self.axis = np.arange(-44, 45, 2)
        self.grid = np.stack(np.meshgrid(self.axis, self.axis), axis=-1).reshape(-1, 2)
        self.ng = len(self.grid)
        self.iz = self.ng // 2
        field = sectors[0]["a"].field
        # Screen the complete 108 arcsec Gaia field for substantial aperture leakage.
        apfrac = []
        for sec in sectors:
            a = sec["a"]
            pts = a.templates(field[["east", "north"]].to_numpy())
            apfrac.append(pts[:, a.ap].sum(axis=1) / pts[0, a.ap].sum())
        field["max_aperture_leakage"] = np.max(apfrac, axis=0)
        field["max_aperture_relative_light"] = (
            field.max_aperture_leakage * field.relative_flux
        )
        field["stress_test"] = (field.separation <= 65) | (
            field.max_aperture_relative_light > 1e-4
        )
        field.to_csv(OUT / f"field_screen_{key}.csv", index=False)
        self.field = field[field.stress_test].reset_index(drop=True).copy()
        self.coords = np.vstack([self.grid, self.field[["east", "north"]].to_numpy()])
        self.extras = self.ng + np.arange(len(self.field))
        self.obs = []
        self.null = []
        self.index = []
        self.norm = []
        self.num = []
        self.forward = []
        self.fractions = []
        self.maps = {}
        for k, sec in enumerate(sectors):
            a, W = sec["a"], sec["W"]
            T = a.templates(self.coords)
            M = T @ W
            q = np.sqrt((M * T).sum(axis=1))
            sigma = mad(sec["off"] @ M[self.iz] / q[self.iz], scale="normal")
            sec["scale"] = sigma
            W = W / sigma**2
            sec["metric"] = W
            M = T @ W
            self.num.append(M)
            self.norm.append(np.sum(M * T, axis=1))
            self.forward.append(T)
            self.fractions.append(T[self.ng :, a.ap].sum(1) / T[self.iz, a.ap].sum())
            obs = sec["raw"] @ M.T
            self.obs.append(obs)
            self.index.append(rng.integers(0, len(sec["off"]), n_null))
            self.null.append(sec["off"][self.index[-1]])
            self.maps[f"s{a.s}_median"] = a.med.reshape(7, 7)
            self.maps[f"s{a.s}_difference"] = sec["raw"].reshape(7, 7)
            self.maps[f"s{a.s}_per_event"] = np.asarray(sec["events"]).reshape(-1, 7, 7)
            self.maps[f"s{a.s}_template_per_ppm"] = T[self.iz].reshape(7, 7)
        self.obs = np.stack(self.obs)
        self.norm = np.stack(self.norm)
        self.den = self.norm.sum(axis=0)
        self.sqrt = np.sqrt(self.den)
        self.z = self.obs.sum(axis=0) / self.sqrt
        self.zo = self.z[self.iz]
        self.alpha = self.zo / self.sqrt[self.iz]
        self.target_z = (
            np.concatenate(self.null, axis=1)
            @ np.concatenate([v[self.iz] for v in self.num])
            / self.sqrt[self.iz]
        )
        self.basis = np.concatenate(self.num, axis=1) / self.sqrt[:, None]
        self.blanks = np.concatenate(self.null, axis=1)
        self.median_noise = mad(self.target_z, scale="normal")
        self.z99 = np.quantile(self.target_z[: n_null // 2], 0.99)
        self.nullz = self.blanks[:n_inj] @ self.basis.T
        self.null_max = []
        for i in range(0, n_null, 512):
            score = self.blanks[i : i + 512] @ self.basis[: self.ng].T
            self.null_max.extend(score.max(axis=1))
        self.null_max = np.asarray(self.null_max)
        self.pos = max_positions(self.z[: self.ng], self.axis)[0]
        self.nu0 = np.hypot(*self.pos)
        self.maps["sky_score"] = self.z[: self.ng].reshape(len(self.axis), -1)
        self.maps["sky_axis_arcsec"] = self.axis
        self.maps["target_null"] = self.target_z
        self.maps["field_null_max"] = self.null_max
        # A single bad sector can drive the standard sum. Repeat the identical
        # statistic after leaving out each sector and retain its minimum.
        zparts = np.asarray([u @ v[self.iz] for u, v in zip(self.null, self.num)])
        loonoise = (zparts.sum(axis=0)[None, :] - zparts) / np.sqrt(
            self.den[self.iz] - self.norm[:, self.iz]
        )[:, None]
        self.minloo = loonoise.min(0)
        self.strongest = np.argmax(zparts, axis=0)
        self.maps["worst_loo_null"] = self.minloo
        self.maps["by_sector_z"] = zparts / np.sqrt(self.norm[:, self.iz, None])
        self.maps["sectors"] = np.array([s["a"].s for s in sectors])
        scores_by_sector = np.asarray(
            [
                u @ v[self.iz] / np.sqrt(n[self.iz])
                for u, v, n in zip(self.null, self.num, self.norm)
            ]
        )
        self.npos = (scores_by_sector > 0).sum(axis=0)
        self.median_null = np.median(scores_by_sector, axis=0)
        self.positive = (self.obs[:, self.iz] > 0).sum()
        self.median_real = np.median(
            self.obs[:, self.iz] / np.sqrt(self.norm[:, self.iz])
        )

    def estimate(self, scale=1.0, center="fit", skip=None):
        num = 0
        den = 0
        for sec in self.sectors:
            a = sec["a"]
            if a.s == skip:
                continue
            T = a.templates(self.grid, scale, center=a.xy0 if center == "wcs" else None)
            M = T @ sec["metric"]
            num = num + M @ sec["raw"]
            den = den + np.einsum("ij,ij->i", M, T)
        z = num / np.sqrt(den)
        e, n = max_positions(z, self.axis)[0]
        return {
            "target": self.key,
            "width_multiplier": scale,
            "center": center,
            "drop_sector": skip,
            "alpha_ppm": num[self.iz] / den[self.iz],
            "z": z[self.iz],
            "east": e,
            "north": n,
            "radius": np.hypot(e, n),
        }

    def inject(self, offset, amp, scale=1.0, center="fit", full=False):
        """Limb-darkened injections. Return trial maps, number of direct pixel replays and their linearity residual."""
        blobs = []
        n = 0
        err = 0.0
        for k, sec in enumerate(self.sectors):
            a = sec["a"]
            T = a.templates(offset, scale, center=a.xy0 if center == "wcs" else None)[0]
            literal, er = replay(sec, T, amp, None if full else 12)
            n += len(literal)
            err = max(err, er)
            if full:
                injected = literal
            else:
                injected = sec["off"] + np.outer(sec["response"] * amp, T)
                injected[: len(literal)] = literal
            idx = self.index[k][: self.n_inj]
            blobs.append(injected[idx])
        trials = np.concatenate(blobs, axis=1) @ self.basis.T
        return trials, n, err

    def recovery(self, amp, scale=1.0, center="fit", full=False):
        z, n, err = self.inject([0, 0], amp, scale, center, full)
        positions = max_positions(z[:, : self.ng], self.axis)
        dp = np.hypot(*positions.T)
        zs = z[:, self.iz]
        alpha = zs / self.sqrt[self.iz]
        good = zs >= 5
        r68, r95 = np.quantile(dp, [0.68, 0.95])
        return (
            {
                "target": self.key,
                "input_ppm": amp,
                "width_multiplier": scale,
                "center": center,
                "replays": n,
                "consistency_err": err,
                "draws": self.n_inj,
                "efficiency_p01": np.mean(zs > self.z99),
                "efficiency_z5": good.mean(),
                "efficiency_z5_within_5as": np.mean(good & (dp <= 5)),
                "alpha_med": np.median(alpha),
                "alpha_p16": np.quantile(alpha, 0.16),
                "alpha_p84": np.quantile(alpha, 0.84),
                "r68": r68,
                "r95": r95,
                "further_than_observed": probability(dp, self.nu0),
                "r95_z5": np.quantile(dp[good], 0.95) if good.any() else np.nan,
            },
            positions,
            z,
        )

    def analyze(self):
        j = self.iz
        primary, positions, stars = self.recovery(self.alpha, full=True)
        self.maps["target_offsets"] = positions
        recover = [primary]
        for scale, center in [(1.15, "fit"), (0.85, "fit"), (1.0, "wcs")]:
            rec, _, _ = self.recovery(self.alpha, scale, center)
            recover.append(rec)
        # The detector is linear on fixed-quality pixels. Free amplitude trials
        # use exact linear scaling of the full native-cadence replay above.
        for amp in [
            250.0,
            500.0,
            750.0,
            1000.0,
            1250.0,
            1500.0,
            1750.0,
            2000.0,
            2500.0,
        ]:
            rec, _, _ = self.recovery(amp)
            recover.append(rec)
        alternatives = [self.estimate(s) for s in (0.85, 1.0, 1.15)] + [
            self.estimate(1, "wcs")
        ]
        for sec in self.sectors:
            alternatives.append(self.estimate(skip=sec["a"].s))
        loo = alternatives[4:]
        nblank = self.n_null // 2
        no = self.target_z
        rec = {
            "target": self.key,
            "sectors": len(self.sectors),
            "events": sum(len(s["centers"]) for s in self.sectors),
            "phase_trials": self.n_null,
            "star_ppm": self.alpha,
            "emp_sigma_ppm": self.median_noise / self.sqrt[j],
            "nominal_z": self.zo,
            "blank_median": np.median(no),
            "blank_scaled_mad": self.median_noise,
            "blank_max": no.max(),
            "n_null_ge_obs": np.sum(no >= self.zo),
            "p_fixed": probability(no, self.zo),
            "n_map_ge_obs": np.sum(self.null_max >= self.z[: self.ng].max()),
            "p_anywhere": probability(self.null_max, self.z[: self.ng].max()),
            "map_max_z": self.z[: self.ng].max(),
            "east": self.pos[0],
            "north": self.pos[1],
            "offset_as": self.nu0,
            "rad68_as": primary["r68"],
            "rad95_as": primary["r95"],
            "p_further_than_observed": primary["further_than_observed"],
            "threshold_p01": self.z99,
            "blank_p01_check": np.mean(no[nblank:] > self.z99),
            "blank_z5_rate": np.mean(no >= 5),
            "z5_recovery": primary["efficiency_z5"],
            "p01_recovery": primary["efficiency_p01"],
            "loo_min_z": min(x["z"] for x in loo),
            "loo_max_radius": max(x["radius"] for x in loo),
        }
        low = rec["loo_min_z"]
        rec.update(
            p_min_loo=probability(self.minloo, low),
            n_min_loo=sum(self.minloo >= low),
            npositive_sectors=self.positive,
            median_sector_z=self.median_real,
            p_sector_median=probability(self.median_null, self.median_real),
            null_top_sector=self.sectors[
                np.argmax(np.bincount(self.strongest[self.target_z >= 5]))
            ]["a"].s
            if np.any(self.target_z >= 5)
            else None,
            blank_ge_z5=sum(self.target_z >= 5),
        )
        near = []
        frac = np.average(self.fractions, axis=0, weights=self.norm[:, j])
        for i, r in self.field.iterrows():
            if i == 0:
                continue
            k = self.ng + i
            offset = np.array([r.east, r.north])
            ratio = r.relative_flux
            needed = self.alpha / frac[i]
            # Equal mean 5-pixel photon perturbation averaged over sectors.
            z, n, err = self.inject(offset, needed, full=(i <= 3))
            dpos = max_positions(z[:, : self.ng], self.axis)
            radii = np.hypot(*dpos.T)
            separation = np.hypot(*(dpos - offset).T)
            target = qscore(z[:, j])
            neighbor = qscore(z[:, k])
            contrast = qscore(self.zo) - qscore(self.z[k])
            hits = (z[:, j] >= 5) & (radii <= primary["r95"])
            matched_preference = probability(target - neighbor, contrast)
            if i <= 4:
                wc, _, _ = self.inject(offset, needed, center="wcs")
                wc_margin = qscore(wc[:, j]) - qscore(wc[:, k])
                wc_rate = np.mean((wc[:, j] >= 5) & (wc_margin >= 0))
                wc_pref = probability(wc_margin, contrast)
            else:
                wc_rate = wc_pref = np.nan
            pref = (target >= neighbor) & (z[:, j] >= 5)
            near.append(
                {
                    "target": self.key,
                    "source_id": r.source_id,
                    "east": r.east,
                    "north": r.north,
                    "separation_as": r.separation,
                    "G": r.phot_g_mean_mag,
                    "Tproxy": r.Tproxy,
                    "relative_flux": ratio,
                    "signal_leakage": frac[i],
                    "aperture_relative_light": frac[i] * ratio,
                    "required_change_percent": needed / ratio / 1e4,
                    "source_injection_equiv_ppm": needed,
                    "z_neighbor_on_data": self.z[k],
                    "delta_chi2_target_minus_neighbor": contrast,
                    "native_replays": n,
                    "consistency_err": err,
                    "draws": self.n_inj,
                    "p_neighbor_ge_observed_preference": matched_preference,
                    "wcs_p_ge_pref": wc_pref,
                    "wcs_error_z5": wc_rate,
                    "neighbor_confused_z5_radius95": hits.mean(),
                    "neighbor_confused_z5_pair": pref.mean(),
                    "target_true_pair_correct": np.mean(
                        qscore(stars[:, j]) > qscore(stars[:, k])
                    ),
                    "neighbor_true_pair_correct": np.mean(target < neighbor),
                    "neighbor_med_error_as": np.median(separation),
                }
            )
        np.savez_compressed(OUT / f"difference_{self.key}.npz", **self.maps)
        print(rec, flush=True)
        print("closest", near[0], flush=True)
        return rec, recover, alternatives, near


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--null", type=int, default=20000)
    arg.add_argument("--trials", type=int, default=2048)
    args = arg.parse_args()
    if args.trials > args.null:
        raise ValueError("Require trials <= null")
    fields = all_stamps()
    out = [[], [], [], []]
    for i, (key, sects) in enumerate(fields.items()):
        run = Search(key, sects, 112358 + i, args.null, args.trials)
        r = run.analyze()
        for j, table in enumerate(r):
            out[j].extend([table] if not j else table)
    for path, tab in zip(
        ["localization", "injections", "sensitivity", "neighbors"], out
    ):
        pd.DataFrame(tab).to_csv(
            OUT / (path + ".csv"), index=False, float_format="%.10g"
        )


if __name__ == "__main__":
    main()
