"""Export a UTF-8 calendar in local civil time for telescope planning."""

import pandas as pd
from transit import out


def calendar(path):
    d = pd.read_csv(out / "conjunctions.csv", dtype={"tic": str})
    d = d.sort_values(["mid_cst"])
    d["priority"] = d.priority.map(
        {
            "none": "无有效交集",
            "low_only": "低空或晨昏边缘",
            "part": "部分脉冲",
            "pulse_only": "完整脉冲，基线不足",
            "full": "完整脉冲和两侧基线",
        }
    )
    d["high_cst"] = d.high_cst.where(d.high_cst.notna(), "无")
    d["low_cst"] = d.low_cst.where(d.low_cst.notna(), "无")
    d["note"] = d.tic.map(
        {
            "63082902": "条件星历，天文夜阈值。核实月距和设备状态",
            "52869343": "仅低空备查，不能作常规精密测光。仅在脉冲模型成立时适用",
        }
    )
    d.columns = [
        "TIC",
        "周期序号",
        "合相中心BTJD_TDB",
        "合相中心北京时间",
        "中心95%下界",
        "中心95%上界",
        "中心68%半宽_分",
        "入窗2.5%时间",
        "出窗97.5%时间",
        "含基线期望开始",
        "含基线期望结束",
        "中心星高_度",
        "中心太阳高度_度",
        "中心月距_度",
        "中心月高_度",
        "几何分类",
        "高质量交集_星高30度太阳负18度",
        "高质量采样分钟_两分钟网格",
        "宽松交集_星高15度太阳负12度",
        "宽松采样分钟_两分钟网格",
        "中心满足相应阈值比例",
        "全脉冲加两侧45分满足阈值比例",
        "比例采用的星高阈值_度",
        "说明",
    ]
    d.to_csv(path, encoding="utf-8-sig", index=False, float_format="%.7f")


if __name__ == "__main__":
    import sys

    calendar(sys.argv[1])
