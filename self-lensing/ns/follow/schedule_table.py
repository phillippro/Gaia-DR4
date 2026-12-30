from pathlib import Path
import pandas as pd
import sys

D = Path(__file__).resolve().parent


def schedule(file):
    nights = pd.read_csv(file).set_index("cycle")
    rows = []

    def add(name, site, mode, lo, hi, mid, minutes, prob, cond, info):
        rows.append(
            dict(
                TIC=name,
                site=site,
                mode=mode,
                start_UTC=lo,
                end_UTC=hi,
                midpoint_RV_UTC=mid,
                requested_minutes=minutes,
                probability=prob,
                condition=cond,
                notes=info,
            )
        )

    ephem = (
        pd.read_csv(D / "ngts/visibility.csv")
        .query("alt_cut==30 and sun_cut==-15")
        .set_index("cycle")
    )

    def insert_center(r):
        kw = {
            k: ephem.loc[r.cycle, k]
            for k in ("dt025_min", "dt16_min", "dt84_min", "dt975_min")
        }
        rows[-1].update(cycle=r.cycle, center_UTC=r.center_UTC, **kw)

    for r in pd.read_csv(D / "south/southern.csv").itertuples():
        add(
            52869343,
            {"CPT": "Sutherland", "COJ": "Siding Spring", "LSC": "Cerro Tololo"}[
                r.site
            ],
            "photometry",
            r.start_UTC,
            r.end_UTC,
            "",
            round(60 * r.hours),
            r.p_block_given_B1,
            "B1 星历已限定穿盘，覆盖脉冲和两侧各30分钟",
            (
                "优先，月距 %.1f 度" % r.moon_sep
                if r.p_block_given_B1 >= 0.95
                else "备选，月距 %.1f 度" % r.moon_sep
            ),
        )
        insert_center(r)
    for r in pd.read_csv(D / "rv/plans.csv").query("plan=='robust_6'").itertuples():
        t = pd.Timestamp(r.mid_UTC)
        add(
            119830871,
            "Lenghu",
            "RV",
            t - pd.Timedelta(minutes=15),
            t + pd.Timedelta(minutes=15),
            t,
            30,
            None,
            "同一光谱仪，单次有效误差0.5 km/s 的模拟",
            "窗口为可用时段，按实际曝光加权中点计时。预估 RV %.1f km/s"
            % r.rv_pred_Gaia_kms,
        )
    for cycle in [347, 350]:
        a = nights.loc[cycle]
        add(
            119830871,
            "Lenghu",
            "photometry",
            a.start_UTC,
            a.end_UTC,
            "",
            300,
            a.p_full_TESS,
            "整晚可见时段完整覆盖概率，含不穿盘轨道，尚未加入新RV",
            "建议在更新星历后从此范围内选连续5小时，每分钟一次。未更新时优先整晚。",
        )
        rows[-1].update(cycle=cycle)
    for r in (
        pd.read_csv(D / "ngts/visibility.csv")
        .query("alt_cut==30 and sun_cut==-15 and cycle in [44,45,47,50,63,65,68,71,89]")
        .itertuples()
    ):
        add(
            52869343,
            "NGTS Paranal",
            "photometry",
            r.start_UTC,
            r.end_UTC,
            "",
            round(
                (pd.Timestamp(r.end_UTC) - pd.Timestamp(r.start_UTC)).total_seconds()
                / 60
            ),
            r.p_both_baselines,
            "B1 星历已限定穿盘，覆盖脉冲和两侧各30分钟",
            f"中心 UTC {r.center_UTC}，中心可见 {100*r.p_center:.1f}%，完整脉冲 {100*r.p_full:.1f}%，月距 {r.moon_sep:.1f} 度"
            + ("。仅可能见尾部，不建议" if r.cycle == 45 else ""),
        )
        insert_center(r)
        rows[-1].update(
            p_center=r.p_center,
            p_complete_pulse=r.p_full,
            mean_covered=r.mean_covered,
        )
    chile = pd.concat(
        [
            pd.read_csv(D / "chile" / (label + ".csv"))
            for label in ("TRAPPIST-South", "SPECULOOS-South")
        ]
    )
    targets = chile.query(
        "alt_cut==30 and sun_cut==-15 and cycle in [44,45,47,50,63,65,68,71,89]"
    )
    for r in targets.itertuples():
        add(
            52869343,
            r.site,
            "photometry",
            r.start_UTC,
            r.end_UTC,
            "",
            round(
                (pd.Timestamp(r.end_UTC) - pd.Timestamp(r.start_UTC)).total_seconds()
                / 60
            ),
            r.p_both_baselines,
            "B1 星历已限定穿盘，覆盖脉冲和两侧各30分钟",
            f"中心可见 {100*r.p_center:.1f}%，完整脉冲 {100*r.p_full:.1f}%，月距 {r.moon_sep:.1f} 度"
            + ("。仅可能见尾部，不建议" if r.cycle == 45 else ""),
        )
        insert_center(r)
        rows[-1].update(
            p_center=r.p_center, p_complete_pulse=r.p_full, mean_covered=r.mean_covered
        )
    north = pd.read_csv(D / "north/windows.csv").query(
        "site!='SAINT-EX' and cycle in [346,349] and p_full>0.1"
    )
    for r in north.itertuples():
        add(
            119830871,
            r.site,
            "photometry",
            r.start_UTC,
            r.end_UTC,
            "",
            round(r.hours * 60),
            r.p_full,
            "整晚完整覆盖及两侧各30分钟，含不穿盘轨道，尚未加入新RV",
            f"若穿盘，完整含基线 {100*r.p_full_given_cross:.1f}%，月距 {r.moon_sep_mid:.1f} 度。补测RV后可缩短。",
        )
        rows[-1].update(cycle=r.cycle)
    centers = pd.read_csv(D / "north/centers_utc.csv").set_index(["site", "cycle"])
    for row in rows:
        if row["TIC"] == 119830871 and row["mode"] == "photometry":
            q = centers.loc[(row["site"], row["cycle"])]
            row["center_UTC"] = q.q50
            row["p_with_baseline_given_cross"] = q.p_cond
            for k in ["025", "16", "84", "975"]:
                row["dt" + k + "_min"] = (
                    pd.Timestamp(q["q" + k]) - pd.Timestamp(q.q50)
                ).total_seconds() / 60
        elif row["TIC"] == 52869343:
            row["p_with_baseline_given_cross"] = row["probability"]
    df = pd.DataFrame(rows)
    for col in ["start", "end", "midpoint_RV", "center"]:
        t = pd.to_datetime(df[col + "_UTC"], format="mixed")
        df[col + "_UTC"] = t
        df.insert(
            df.columns.get_loc(col + "_UTC") + 1,
            col + "_Beijing",
            t + pd.Timedelta(hours=8),
        )
    df.sort_values(["start_UTC", "site"]).to_csv(
        D / "Gaia_SL_Followup_2027_2029.csv",
        index=False,
        encoding="utf-8-sig",
        float_format="%.9g",
    )


if __name__ == "__main__":
    schedule(sys.argv[1] if len(sys.argv) > 1 else D.parent / "tic/results/nights.csv")
