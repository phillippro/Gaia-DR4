"""Human-readable observing plan. All entries are predictions, not bookings."""

from pathlib import Path
import pandas as pd

base = Path(__file__).resolve().parent
out = base / "results"
file = out / "TIC63082902_Windows_2027_2028.csv"
labels = {
    "full": "完整脉冲及双侧各约45分钟",
    "pulse_only": "完整脉冲，基线受限",
    "part": "部分脉冲",
    "none": "不可用",
    "preferred": "优先核查",
    "possible": "备选",
    "solar_exclusion": "太阳角不合要求",
    "moon_review": "复核月距",
}


def minute(x):
    return pd.Timestamp(x).round("min").strftime("%Y-%m-%d %H:%M")


def build():
    q = []
    info = pd.read_csv(base / "tianyu/nights.csv").set_index("cycle")
    for name in ("back", "front"):
        for r in pd.read_csv(out / f"{name}.csv").itertuples():
            h = name == "back"
            centers = h and r.priority != "solar_exclusion"
            c = r.cycle
            q.append(
                {
                    "目标": "TIC 63082902",
                    "事件": "HST 紫外次食" if h else "天语 自透镜",
                    "几何筛选": labels[r.priority],
                    "周期编号": c,
                    "中心UTC": minute(r.mid_utc),
                    "中心北京时间": r.mid_cst,
                    "中心95%下限UTC": r.mid025_utc,
                    "中心95%上限UTC": r.mid975_utc,
                    "中心95%下限北京时间": r.mid025_cst,
                    "中心95%上限北京时间": r.mid975_cst,
                    "事件外包络起UTC": r.first025_utc,
                    "事件外包络止UTC": r.last975_utc,
                    "HST保守全食起UTC": minute(r.safe_total_start_utc) if h else "",
                    "HST保守全食止UTC": minute(r.safe_total_end_utc) if h else "",
                    "HST理想前侧食外序列中心UTC": r.pre_post_utc.split(" / ")[0]
                    if centers
                    else "",
                    "HST理想后侧食外序列中心UTC": r.pre_post_utc.split(" / ")[1]
                    if centers
                    else "",
                    "HST±3小时最小日距度": round(r.min_sun_deg, 1) if h else "",
                    "HST±3小时最小月距度": round(r.min_moon_deg, 1) if h else "",
                    "天语建议开始北京时间": r.start_cst if not h else "",
                    "天语建议结束北京时间": r.end_cst if not h else "",
                    "天语中点星高度度": round(r.alt_mid_deg, 1) if not h else "",
                    "天语中点月距度": round(r.moon_dist_deg, 1) if not h else "",
                    "天语中点月高度度": round(r.moon_alt_deg, 1) if not h else "",
                    "天语每5分钟白噪声预算ppm": round(info.loc[c, "white_med"])
                    if not h and c in info.index
                    else "",
                    "中心BJD_TDB减2457000": r.btjd_tdb,
                    "备注": "地心近似，待APT及安全核查"
                    if h
                    else "冷湖站心，星高≥30°，太阳≤−18°，未扣天气与设备停机",
                }
            )
    df = pd.DataFrame(q).sort_values("中心UTC")
    return df


if __name__ == "__main__":
    df = build()
    assert len(df) == 142 and df["中心UTC"].is_unique
    df.to_csv(file, index=False, encoding="utf-8-sig")
    print(df["几何筛选"].value_counts())
