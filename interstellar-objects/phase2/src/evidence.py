"""Stress-test isolated motion against fixed sources with linear photocentre drift.
Avoid multiplying these per-visit factors by the linkage Bayes factors, which
use the same slopes. The field term is a conditional local approximation.
"""

from robust import *
import io


def score(q, width):
    b, v, l, _ = q
    return logsumexp(l + density(b, v + width**2))


def run():
    raw = pd.read_parquet(B / "data" / "ccd.parquet")
    raw = raw[raw.astrometric_outcome_ccd == 1].sort_values("epoch")
    ref = pd.read_csv(B / "results" / "screening.csv")
    stress = pd.read_csv(B / "results" / "alerts_review.csv")
    out = []
    diagnostics = []
    data = []
    field = pd.read_csv(R / "field.csv").set_index("tid")
    control = (
        pd.read_csv(R / "field_controls.csv")
        .query("radius>0")
        .groupby("tid")
        .hit.agg(["sum", "size"])
    )
    for label, subset in [
        ("alerts", stress.source_id),
        ("four_plus", ref[ref.n_sm >= 4].source_id),
        ("priority", ids),
    ]:
        for tid, a in raw[raw.source_id.isin(subset)].groupby("transit_id"):
            sid = int(a.source_id.iloc[0])
            if len(a) < 2:
                continue
            t, y, v, ev, al = project(a)
            q = mixture(t, y, v)
            if (
                len(t) >= 3
                and np.ptp(t) >= 9
                and a.astrometric_outcome_transit.iloc[0] == 1
            ):
                fit = summarize(q)
                diagnostics.append(
                    [
                        label,
                        sid,
                        tid,
                        len(t),
                        fit["slope"],
                        fit["logBF"],
                        (score(q, np.hypot(15, 1)) - score(q, 1)) / np.log(10),
                    ]
                )
            if label != "priority":
                continue
            g = field.loc[tid]
            h = control.loc[tid]
            p0 = (h["sum"] + 0.5) / (h["size"] + 1)
            hit = g.other_repeats > 0
            # Empirical local chance of >=1 recurrence within 0.5 arcsec. Parameter r
            # is probability of recovering the star at least once in the other windows.
            for drift in [0, 0.3, 1, 2, 4]:
                for r in [0.3, 0.7, 0.95]:
                    p1 = r + (1 - r) * p0
                    lf = np.log10(p0 / p1 if hit else (1 - p0) / (1 - p1))
                    la = (score(q, np.hypot(15, drift)) - score(q, drift)) / np.log(10)
                    out.append(
                        [
                            sid,
                            tid,
                            int(g.visit),
                            drift,
                            r,
                            hit,
                            h["sum"],
                            p0,
                            la,
                            lf,
                            la + lf,
                        ]
                    )
            if sid == -4165652495:
                path = O / "catalogs" / f"{tid}_DR3.txt"
                lines = [
                    l
                    for l in path.read_text().splitlines()
                    if l and not l.startswith("#")
                ]
                stars = pd.read_csv(
                    io.StringIO("\n".join([lines[0]] + lines[3:])), sep="\t", dtype=str
                )
                tm = sel[sel.tid == tid].iloc[0]
                dt = Time(tm.tutc + jd0, format="jd", scale="utc").jyear - 2016
                orig = vec(tm.ra, tm.dec)
                ac = np.cross(orig, al)
                ccd = vec(a.ra.values, a.dec.values)
                for star in stars.itertuples():
                    de = float(star.DE_ICRS)
                    ra = float(star.RA_ICRS)
                    ra += (
                        float(star.pmRA.strip() or 0)
                        * dt
                        / 3.6e6
                        / np.cos(np.radians(de))
                    )
                    de += float(star.pmDE.strip() or 0) * dt / 3.6e6
                    delta = (vec(ra, de) - orig) * M
                    if np.linalg.norm(delta) > 1500:
                        continue
                    vals = (ccd - vec(ra, de)) @ al * M
                    data.append(
                        [
                            sid,
                            tid,
                            star.Source.strip(),
                            star.Gmag.strip(),
                            ra,
                            de,
                            np.linalg.norm(delta),
                            delta @ al,
                            delta @ ac,
                            vals[0],
                            vals[-1],
                        ]
                    )
    z = pd.DataFrame(
        out,
        columns="source_id tid visit drift recovery repeated shifted_hits p_chance logBF_slope logBF_field logBF_isolated_fixed".split(),
    )
    z.to_csv(R / "drift.csv", index=False)
    print(z.query("drift==1 and recovery==.7").round(3).to_string(index=False))
    a = pd.DataFrame(
        diagnostics, columns="sample source_id tid n slope logBF logBF_drift1".split()
    )
    a.to_csv(R / "comparison.csv", index=False)
    print(
        a.groupby("sample").agg(
            {
                "source_id": "nunique",
                "tid": "size",
                "logBF": lambda l: sum(l > 3),
                "logBF_drift1": lambda l: sum(l > 3),
            }
        )
    )
    stars = pd.DataFrame(
        data,
        columns="source_id tid dr3 G ra dec sep_mas al ac first_al_rel last_al_rel".split(),
    )
    stars.to_csv(R / "neighbors.csv", index=False)
    print(stars.to_string(index=False))


if __name__ == "__main__":
    run()
