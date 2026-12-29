import os, pandas as pd, numpy as np

ids = [27, 4, 32]
a = pd.read_csv("audit.csv").set_index("target")
s = pd.read_csv("search.csv")
g = pd.read_csv("grid.csv")
c = pd.read_csv("curvature.csv")
D = {j: np.percentile(np.load(f"draw{j}.npy"), [16, 50, 84], axis=0) for j in ids}


def row(j, T=20, n=100, v=1, m="quiet"):
    return s.query("bh==@j & years==@T & peryr==@n & sigma==@v & model==@m").iloc[0]


def pct(x):
    return f"{x*100:.1f}%"


def table(h, r):
    return (
        "<table><tr>"
        + "".join("<th>" + k + "</th>" for k in h.split("|"))
        + "</tr>"
        + "".join("<tr>" + "".join(f"<td>{i}</td>" for i in l) + "</tr>" for l in r)
        + "</table>"
    )


def bars():
    z = ""
    for j in ids:
        for t in [10, 15, 20]:
            x = row(j, t).power
            z += f'<div class="bar"><b>{("BH"+str(j)) if t==10 else ""}</b><span>{t} 年</span><i><em style="width:{x*250}%;background:{["#95c8c1","#479f9b","#126469"][[10,15,20].index(t)]}"></em></i><strong>{pct(x)}</strong></div>'
    return z


def plot():
    z = '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 690 215" width="100%">'
    for k, j in enumerate(ids):
        x0 = 39 + 224 * k
        z += f'<text x="{x0}" y="16">BH{j}</text>'
        for v in [-400, 0, 400]:
            y = 109 - v * 0.17
            z += f'<path d="M{x0} {y}h193" stroke="#cbdadd"/><text x="{x0-4}" y="{y+4}" font-size="10" text-anchor="end">{v}</text>'
        for r in pd.read_csv(f"rv{j}.csv").itertuples():
            if np.isfinite(r.rv) and abs(r.rv) < 485:
                z += f'<circle cx="{x0+193*r.phase/(2*np.pi)}" cy="{109-r.rv*.17}" r="3" fill="{"#107b76" if r.valid else "#d78245"}"/>'
        z += f'<text x="{x0}" y="205">0</text><text x="{x0+174}" y="205">1.0</text>'
    return z + "</svg>"


pages = []


def page(tag, title, body):
    pages.append(
        f"<section><header>GAIA DR4　 /　 BLACK HOLE DYNAMICS <b>{tag}</b></header><h1>{title}</h1>{body}<footer>2026.12.29　　 BH27　/　BH4　/　BH32 <b>{len(pages)+1:02d}　 /　06</b></footer></section>"
    )


page(
    "01　观测决策",
    "能从轨道变化测出黑洞自旋吗？",
    f"""
<div class="call">三个目标中，BH27 最值得先观测。在允许恒星四极矩产生未知频率的进动后，测试的 90 组方案都未达到 90% 的平均检出率。继续提高单次 RV 精度的收益取决于能否独立确定恒星自转轴的运动。</div>
<h2>用 1 m/s 的单次精度，每年观测 100 次</h2>
<p>下图给出低活动情景中，加入 Lense–Thirring（LT）振幅漂移项后通过检验的比例。投影自旋固定为 0.5，恒星四极矩与相位未知。每组按无 LT 模拟的第 99 百分位设限，横轴满格为 40%。</p>
{bars()}
<h2>20 年后，结果对自旋方向和活动程度有多敏感？</h2>
{table('目标|低活动 · 固定投影|低活动 · 随机方向|高活动 · 固定投影|高活动 · 随机方向',[[f'BH{j}',pct(row(j).power),pct(row(j).isotropic),pct(row(j,m="active").power),pct(row(j,m="active").isotropic)] for j in ids])}
<p>随机方向试验取自旋模长 χ = 0.7、各向同性，并抽取轨道响应。两种活动水平是对处理后残差的假设。检出率衡量给定模型下分离额外线性漂移的能力；未知的其他长期力矩也可能产生同样信号。</p>
<aside>实测部分为 Gaia DR4 历史轨道复核。2027 年起的所有观测均为模拟，当前数据没有给出黑洞自旋测量。</aside>""",
)
page(
    "02　实测数据",
    "用逐历元观测重新检查轨道",
    f"""
{table('目标|Gaia DR4 source_id|周期 / 天|AL 过境 / CCD|RV 有限 / 有效|光谱数',[[f'BH{j}',x,p,f'{int(a.loc[j].al)} / {int(a.loc[j].ccd)}',f'{int(a.loc[j].finite)} / {int(a.loc[j].valid)}',int(a.loc[j].spectra)] for j,x,p in zip(ids,['4477619404565816448','6081751760764752640','4072369144058313216'],[1.312538,1.877802,3.9614])])}
<h2>历史 RV 随轨道相位变化</h2>
{plot()}
<aside>纵轴为 km/s，横轴为圆轨道相位，0 对应拟合速度最大值。绿色为有效，橙色为带无效标记的值。图中省略 |RV| ≥ 485 km/s 的离群点，拟合保留全部有限值并稳健降权。</aside>
{table('目标|天测 Δχ²|RV 半振幅|Ca II 半振幅|RV 近轨道点|Ca II 一致点',[[f'BH{j}',f'{r.gain:.1f}',f'{r.K:.1f}',f'{r.Kca:.1f}',int(r.inlier),int(r.match)] for j,r in a.iterrows()])}
<p>两个半振幅均以 km/s 计。固定文献周期，用 Cauchy 损失拟合圆轨道，误差以平方和加入 12 km/s，近轨道点取 3 倍合成误差以内。仅用有效 RV 时，BH4 和 BH32 得到 328.2 和 276.5 km/s。BH27 无有效管线速度，结果对筛选敏感。</p>
<p>在 846–870 nm 逐次光谱上，用三条 Ca II 高斯吸收线扫描 ±650 km/s，步长 2 km/s。以 RV 解初始化稳健拟合，统计偏差小于 50 km/s 的历元。两列取自同一批光子，不能重复计权。未找到可核实的额外地面精密 RV 序列。</p>
<aside>Δχ² 比较五参数与增加四个圆轨道系数的拟合，仅反映已知周期下的轨道信息。三个目标均未用历史数据宣称检出 LT。</aside>""",
)


def ci(j, k, d):
    l, m, h = D[j][:, k]
    return f"{m:.{d}f} [{l:.{d}f}, {h:.{d}f}]"


page(
    "03　物理模型",
    "从轨道几何到自旋投影",
    f"""
<h2>圆轨道近似下的中位数与 16%–84% 区间</h2>
{table('目标|倾角 / 度|黑洞质量 / 太阳质量|B / (m/s/年)',[[f'BH{j}',ci(j,0,1),ci(j,1,1),ci(j,4,3)] for j in ids])}
<p>沿扫描方向（AL）取 AGIS 使用的 CCD，按逆方差合并到每次过境，并加入 0.04 mas 误差下限。时间从 J2010.0 TCB 纳秒转到太阳系质心。RV 的时间已做质心改正。联合使用位置、自行、视差及圆轨道线性系数的协方差，扣除星表给出的视差偏差，另加 0.02 mas 系统误差。</p>
<p>每源抽取 16 万组各向同性轨道法向、RV 系数与恒星质量，以天测似然对物理轨道加权并边缘化视差。三颗可见星的质量中心依次为 0.90、1.12、0.89 个太阳质量，标准差 0.08，黑洞质量截在 50 个太阳质量以下。有效样本约 2011、3394、7942。固定周期、零偏心率和近似 RV 协方差会低估部分误差。</p>
<div class="call">BH32 的倾角约 111°，文献给出 66°。两者接近互补，未解决轨道方向差异。下文只用 |cot i|，保留对倾角幅度的不确定性，不判断自旋正负。</div>
<h2>1.5PN 自旋–轨道耦合</h2>
<div class="eq">Ω₁ = (2 + 3m/2M) (G/c³) M²/(M+m) (2π/P)²<br>B = |K cot i| Ω₁　　　 |dK/dt| = B |χₚ|</div>
<p>M、m 分别为黑洞和恒星质量。Ω₁ 为单位自旋的进动系数，圆轨道下三个目标依次为 1.76、0.88、0.22 角秒/年。χₚ 是自旋矢量在改变视线倾角的方向上的分量。自旋与轨道对齐或轨道恰好侧向时，一阶振幅漂移消失。</p>
<p>最大自旋下 20 年天测位移尺度约 0.021、0.0065、0.0015 μas。历史天测主要约束几何。历史 RV 以 km/s 计，无法直接提供 m/s 级长期锚点。</p>""",
)


def need(j, t, v):
    z = g.query('bh==@j & years==@t & sigma==@v & model=="quiet" & power05>=0.9')
    return "—" if z.empty else str(int(z.peryr.min() * t))


page(
    "04　观测成本",
    "测出总漂移需要多少次 RV？",
    f"""
<p>先假设恒星四极矩贡献已完全扣除。取中位响应和 |χₚ| = 0.5，对应三颗星每年的漂移为 0.182、0.093、0.053 m/s。表内为低活动下达到 90% 检出率的最少总历元数，仅在离散网格内比较。</p>
{table('目标|基线|1 m/s|3 m/s|5 m/s',[[f'BH{j}',f'{t} 年',*[need(j,t,v) for v in [1,3,5]]] for j in ids for t in [10,15,20]])}
<aside>“—”表示增加至每年 150 次仍未达标。每年最少测试 10 次，故更长基线可能给出更高的表列总数。该表不能用于承诺独立测出 LT。</aside>
<h2>哪些噪声限制了观测？</h2>
<p>每年在 175 天内随机选 10、20、30、50、75、100 或 150 个不同夜晚，夜内偏移最多 0.18 天。每个方案 6 套采样。单次白噪声取 0.1、0.3、0.5、1、2、3、5、10、30、100 m/s。未加入天气、曝光展宽和实际台址可见性。</p>
<p>拟合基频两分量、相位线性和二次漂移、常数零点、二倍频潮汐项及其线性变化、振幅斜率。活动协方差为 A² exp(−|Δt|/32 天) cos(2πΔt/P)，各季独立。低、高活动的 A 为 0.3、3 m/s，每季二倍频两系数散布为 0.5、5 m/s。另设白噪声对照。</p>
<p>在每个网格以广义最小二乘（GLS）斜率及方差为充分统计量，抽取 3 万次噪声和信号。历史 RV 各自扣除零点后压缩为一个弱振幅约束。假定噪声模型已知，无长期跨仪器漂移。</p>
<div class="call">以 BH27 为例，10 年共 200 次、每次 1 m/s 时，固定投影下的总漂移检出率为 96.4%；若自旋模长为 0.7 且方向随机，降至 50.0%。</div>""",
)
page(
    "05　归因检验",
    "恒星四极矩能否与 LT 分开？",
    f"""
<p>在短弧内，两者都乘以同一个 RV 基函数 t cos φ。若给经典漂移任意自由的斜率，联合设计矩阵秩亏，任何精度都不能单独辨认 LT。可行的区分线索是恒星自转轴进动产生的曲率。</p>
<h2>未知进动频率，观测 20 年，低活动</h2>
{table('单次误差|每年次数|总历元|BH27|BH4|BH32',[[f'{v} m/s',n,n*20,*[pct(row(j,20,n,v).power) for j in ids]] for n,v in [(100,3),(30,1),(100,1),(150,.3),(150,.1)]])}
<p>每次注入从 65 个等对数间隔的 J₂ 值中抽取一个，范围 10⁻⁶ 至 3×10⁻⁵。自转与轨道近对齐，两个小角分量各取 1° 高斯散布。假设同步自转、转动惯量系数 0.08，恒星半径依次为 1、1.12、1.2 个太阳半径。以上为灵敏度假设，无实测 J₂ 先验。</p>
<div class="eq">ν ≈ Ω<sub>dS</sub> − (3/2) n J₂ (R/a)² (1 + L/S<sub>★</sub>)</div>
<p>ν 含恒星自转的测地进动与经典反向进动，n 为平均运动，L/S 为轨道与恒星自转角动量比。零模型对 ν 扫描，拟合振幅中的正余弦项；备择模型额外拟合线性 LT 项。两模型分别取最小 χ²，比较差值。用 QR 压缩保留全部候选列的投影信息。</p>
<p>每个设计独立生成 6000 个零信号校准阈值，再用 6000 组配对噪声测试零信号与注入。90 组实测误报率为 0.72%–1.52%，检出率最大二项标准误约 0.65 个百分点。各组使用一套采样，误报率针对所设 J₂ 混合总体，未对三目标联合校正。</p>
<div class="call">同为 20 年、每年 100 次、1 m/s，BH27 在 J₂ &lt; 4×10⁻⁶ 时仅检出 3.3%，在 J₂ ≥ 10⁻⁵ 时约 78.7%。较快的进动更容易留下可分辨的曲率。</div>""",
)
page(
    "06　后续观测",
    "先验证恒星，再投入长期监测",
    f"""
<h2>如果已独立确定进动频率</h2>
<p>20 年、每年 100 次、单次 1 m/s、低活动，固定投影 0.5。每组在白化后的逐点数据中加入潮汐、恒星进动与噪声，用 4000 次重复拟合检查 GLS。下表给出检出率，最后一列为 J₂ = 10⁻⁵ 时投影自旋的条件标准误。</p>
{table('目标|J₂ = 10⁻⁶|3×10⁻⁶|10⁻⁵|3×10⁻⁵|σ(χₚ)',[[f'BH{j}',*[pct(x) for x in r.power],f'{r.err_proj.iloc[2]:.3f}'] for j in ids for r in [c.query('bh==@j & years==20 & model=="quiet" & J2>0')]])}
<p>条件误差固定轨道几何、频率和噪声参数。它不能作为黑洞自旋模长的误差。即使 LT 确实产生了所有剩余漂移，通常也只能给出 χ ≥ |χₚ|。未知频率下，单一线性斜率与慢进动仍高度相关。</p>
<h2>建议先完成两个观测季的可行性试验</h2>
<p><b>BH27 优先。</b>每季先取 20–30 个覆盖正负速度极值及合相的独立历元，保留短曝光子谱。用谱线轮廓、活动指标和同步多色测光检查斑点与潮汐项。检验分季 K 是否对谱线选择、曝光积分和相位覆盖敏感。</p>
<p><b>BH4 作为对照，BH32 先复核轨道。</b>独立测量自转展宽、恒星半径、倾角和自转周期。用实际残差重估相关噪声；只有在外部观测能约束进动或监测出现可辨曲率后，再评估千历元计划。</p>
<aside>范围限制　此处仅检验振幅通道。未拟合完整偏心后牛顿轨道、动态潮汐和逐像素谱线，也未注入第三体、跨季磁周期、视线几何长期变化或仪器漂移。真实归因须逐项排除。历史 RV 仅用于轨道几何与总漂移弱约束，曲率实验用未来 RV。</aside>
<h2>数据与参考</h2>
<aside>ESA / Gaia / DPAC　DR4 DataLink · EPOCH_ASTROMETRY、EPOCH_PARAMETERS_RVS_SINGLE、EPOCH_SPECTRUM_RVS 及 TAP gaia_source。<br>
<a href="https://arxiv.org/abs/2612.33435">Gaia’s Eleven，表 A.1</a>　·　<a href="https://arxiv.org/abs/2612.04279">Gaia DR4 休眠黑洞，BH4</a>　·　<a href="https://arxiv.org/abs/2612.04042">DR4 逐次光谱</a>　·　<a href="https://arxiv.org/abs/2001.11405">双星四极矩与 LT</a><br>
<a href="https://github.com/phillippro/Gaia-DR4/tree/main/black-hole-relativity/lt-dr4">GitHub　phillippro/Gaia-DR4　/　black-hole-relativity　/　lt-dr4</a></aside>""",
)
css = """@page{size:A4;margin:0}*{box-sizing:border-box}body{margin:0;color:#193045;font:14px/1.59 "Noto Sans CJK SC",sans-serif}section{position:relative;padding:46px 52px;width:210mm;height:297mm;break-after:page}header,footer{font-size:12px;letter-spacing:1.4px;color:#176962;border-bottom:2px solid;padding-bottom:11px}header b,footer b{float:right}footer{position:absolute;bottom:28px;left:52px;right:52px;border-top:1px solid #abc;border-bottom:none;padding:9px 0 0}h1{font-size:29px;margin:17px 0}h2{font-size:18px;margin:17px 0 7px;color:#126963}p{margin:10px 0}table{width:100%;border-collapse:collapse;font-size:13.5px;margin:12px 0;text-align:center}th{background:#18384f;color:white;font-weight:500}td,th{padding:6px 4px;border-bottom:1px solid #d4e1e5}tr:nth-child(odd){background:#edf4f5}aside{color:#486074;font-size:13px;line-height:1.65}.eq,.call{background:#e6f3f1;padding:13px 17px;border-left:4px solid #1a827a;margin:13px 0}.eq{font:17px/1.6 "DejaVu Serif";text-align:center}.bar{display:flex;align-items:center;gap:8px;height:27px;font-size:13px}.bar b,.bar strong{width:60px}.bar span{width:52px}.bar i{flex:1;background:#f0f4f5}.bar em{height:14px;display:block}a{color:#146d71}svg{font-size:12px;fill:#193045}"""
from weasyprint import HTML

HTML(
    string="<meta charset=utf-8><style>" + css + "</style>" + "".join(pages)
).write_pdf("Gaia_LT_DR4_CN.pdf")
