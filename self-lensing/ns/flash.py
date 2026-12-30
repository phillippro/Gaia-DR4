"""High-amplitude visit: two correlated orbit families, explicit retention of both nodes."""

from search_ns import *
from scipy.stats import chi2


def audit():
    sid = 6779088904410704000
    tid = 38406034641790016
    data = pd.read_parquet("cache/epoch_photometry.parquet")
    data = data[data.source_id == sid]
    v = data[data.transit_id == tid].iloc[0]
    with np.load(base / f"phot/{sid}.npz") as z:
        j = z["tid"] == tid
        t, f, e, flags = [z[k][j][0] for k in ("t", "flux", "err", "flags")]
    ref = np.nanmedian(data.gf)
    pd.DataFrame(
        dict(
            AF=range(1, 10),
            dt_s=(t - t[0]) * 86400,
            ppm=(f / ref - 1) * 1e6,
            err_ppm=e / ref * 1e6,
            flag=flags,
        )
    ).to_csv(out / "flash_ccd.csv", index=False)
    c = np.sum(((f - np.average(f, weights=e**-2)) / e) ** 2)
    print("chi2", c)
    result = []
    for r in cohort().query("source_id==@sid").itertuples():
        total = 0
        xx = []
        for i in range(20):
            x = samples(r, 100000, seed=3840 + i)
            total += len(x)
            xx.append(x[x[:, 2] < 1])
        y = np.vstack(xx)
        y[:, 4] = 2e6 * y[:, 6] ** 2 / (1 - 0.5 / 3)
        h = y[abs(dtime(y, [v["gt"]])[:, 0]) < duration(y) / 2]
        peak = h[:, 4] * (0.5 + 0.5 * np.sqrt(1 - h[:, 2] ** 2))
        result.append(
            dict(
                source_id=sid,
                origin=r.origin,
                n=total,
                cross=len(y),
                hits=len(h),
                p_visit=len(h) / total,
                peak_med_ppm=np.median(peak),
                peak_max_ppm=max(peak),
                duration_med_h=np.median(duration(h)) * 24,
                duration_min_h=min(duration(h)) * 24,
                chi2_CCD=c,
                dof=len(t) - 1,
            )
        )
    print(result)
    pd.DataFrame(result).to_csv(out / "flash.csv", index=False)


if __name__ == "__main__":
    audit()
