"""Chinese mass-radius study, with a preserved two-target and survey archive."""

from pathlib import Path
import math
import argparse, sys, subprocess, tempfile
import fitz
import pandas as pd
from weasyprint import HTML
from charts import plot_masses, plot_pulses, plot_sed, plot_scan

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
import pair_report as pair
from pair_report import table, kpi, image

data = here / "results"
url = "https://github.com/phillippro/Gaia-DR4/tree/main/self-lensing/pair/mass_radius"
css = (
    pair.style
    + """
.lead{margin:0 0 13px} h1{font-size:27px} h2{margin-top:14px}
caption{font-size:12px;text-align:left}
p{margin:5px 0 8px} .num{font-family:"DejaVu Sans", "Noto Sans CJK SC"}
.eq{padding:10px;font-size:15.4px}
h3{font-size:15px;margin:10px 0 5px}
"""
)


def build():
    q = pd.read_csv(data / "intervals.csv").set_index(["model", "parameter"])
    aux = pd.read_csv(data / "interpretation.csv").set_index(["model", "quantity"])
    di = pd.read_csv(data / "diagnostics.csv").set_index("model")

    def ci(tag, k, digits=2):
        z = q.loc[(tag, k)]
        return f"{z.p50:,.{digits}f} [{z.p16:,.{digits}f}, {z.p84:,.{digits}f}]"

    def line(tag, key):
        return (
            key,
            ci(tag, "M2", 3),
            ci(tag, "R_earth", 3),
            f"{q.loc[(tag, 'peak_phys'), 'p50']:,.0f}",
        )

    pages = []

    def page(tag, title, body):
        pages.append((tag, title, body))

    page(
        "01   /   RESULT",
        "TIC 63082902 的自透镜为何偏亮？",
        f"""
    <p class="lead">把次食、光谱能量分布和轨道放在同一模型中，白矮星的遮挡比按文献半径推算的弱。它解释了部分增亮。剩余差异在像素差分中明显，在考虑相关噪声的孔径光变中较弱。</p>
    {
            kpi(
                [
                    ("1.097", "伴星质量 / 太阳质量"),
                    ("0.910", "伴星半径 / 地球半径"),
                    ("1,088", "留出预报峰值 / ppm"),
                    ("1,527", "自由峰值 / ppm"),
                ]
            )
        }
    <h2>在什么条件下能测出质量和半径？</h2>
    {
            table(
                "联合后验|中位数 [16%, 84%]|主要约束",
                [
                    (
                        "白矮星质量 / 太阳质量",
                        ci("joint", "M2", 3),
                        "RV 质量函数、主星质量、倾角",
                    ),
                    (
                        "白矮星半径 / 地球半径",
                        ci("joint", "R_earth", 3),
                        "远紫外、次食与大气模型",
                    ),
                    (
                        "白矮星有效温度 / K",
                        ci("joint", "T2", 0),
                        "远紫外与 TESS 通量比",
                    ),
                    (
                        "主星半径 / 太阳半径",
                        ci("joint", "R1", 3),
                        "视差、光学与红外绝对流量",
                    ),
                    (
                        "次食深度 / ppm",
                        ci("joint", "depth_occ", 0),
                        "11 次白矮星被遮挡",
                    ),
                    (
                        "联合物理峰值 / ppm",
                        ci("joint", "peak_phys", 0),
                        "亮度分布、轨道与两星半径",
                    ),
                ],
            )
        }
    <p class="note">联合解采用主星质量 0.65 ± 0.055 个太阳质量的先验，远紫外主要来自纯氢大气白矮星，近紫外允许其他辐射。区间只计该模型内的不确定度。没有套用白矮星质量–半径关系，也未把文献的半径作为主解输入。</p>
    <p>把前合相留作独立检验，预报与自由拟合的峰值中位数相差约 440 ppm。固定窗口的像素差分则为 1,683 ± 208 ppm，预报 927 [835, 1,019] ppm。两种统计量共享原始数据，偏离程度不能直接合并。</p>
    <h2>能独立测到哪一步？</h2>
    <p>移除前合相后仍得到 {
            ci("forecast", "R_earth", 3)
        } 个地球半径。当前半径精度主要来自辐射测量。只让脉冲约束遮挡时，似然在零遮挡端最高，尚无正的半径下限。单独调整引力放大强度得到约 1.46 ± 0.26 个太阳质量，精度不足以替代动力学质量。</p>
    <aside><b>最值得做的观测</b>是后合相内外的远紫外与近紫外差分测光。它能直接分离随白矮星消失的辐射。前合相的独立多色测光则检验异常增亮能否跨仪器重现。</aside>
    <p class="note">本次分析共八页。其后保留双目标报告及首轮搜索，沿用原页码。对本目标的振幅和质量半径，请采用本部分的区分与条件。<a href="{
            url
        }">代码与复算说明</a>　·　<a href="{
            url
        }/results/intervals.csv">后验分位数</a></p>""",
    )
    page(
        "02   /   PHOTOMETRY",
        "把理论和观测放进相同的时间窗口",
        f"""
    <p class="lead">1,683 ppm 是固定星历的像素差分，采用特定时间权重。脉冲中心的瞬时峰值、窗口平均量与各历元拟合出的模板峰值需要分别比较。</p>
    {image(plot_pulses())}
    <p class="note">点为半小时分箱，误差棒为跨事件均值标准误。实线和色带为联合模型按十分钟曝光积分的中位数及 68% 区间。展示时用距中心超过 1.8 小时的数据拟合直线，似然直接使用各曝光和投影协方差。</p>
    <h2>留出八次增亮，只用其他数据预报</h2>
    {
            table(
                "统计方式|实测 / ppm|预报 / ppm|检验",
                [
                    (
                        "相关噪声孔径拟合，8 次",
                        "1,527 ± 297",
                        "1,088 [982, 1,195]",
                        "模板峰值",
                    ),
                    (
                        "历史像素差分，9 次",
                        "1,683 ± 208",
                        "927 [835, 1,019]",
                        "固定窗口",
                    ),
                    (
                        "同一像素算法，去掉短基线",
                        "1,546 ± 222",
                        "928 [836, 1,020]",
                        "固定窗口",
                    ),
                    (
                        "同一窗口改用五像素孔径，8 次",
                        "1,534 ± 314",
                        "928 [836, 1,020]",
                        "固定窗口",
                    ),
                ],
                "compact",
            )
        }
    <p>第 72 扇区一段短基线可用于像素差分，十分钟分箱后不满足两侧基线要求。历史算法中该扇区权重约 36%。剔除该事件使差分减少 137 ppm。八次同窗的两种测量只差 12 ± 224 ppm。</p>
    <aside><b>两个约 660 ppm 的来源。</b> 旧版采用 1.54 个地球半径时，理论瞬时峰值约 660 ppm，投影到原窗口为 558 ppm。另一个 660 ppm 来自宽半径先验下的窗口预测。旧结果没有唯一的“理论振幅”。</aside>
    <p class="note">预报完全移除前合相似然，仍利用其他相位固定的噪声参数。自由峰值为同一形状的广义最小二乘振幅与典型条件误差。各行共享曝光，不能相乘或合并显著性。</p>""",
    )
    page(
        "03   /   FINITE SOURCE",
        "临边昏暗增强脉冲，白矮星本体削弱脉冲",
        f"""
    <p class="lead">爱因斯坦半径约为主星半径的 2.34%。透镜位于星盘内部时，大源近似已很准确。最大的改动来自遮挡面积随半径平方变化。</p>
    <div class="eq">R<sub>E</sub>² = 4GM₂z / c²　　 ΔF / F ≃ (1 − β) (2R<sub>E</sub>² − R₂²) I(μ) / (R₁² ⟨I⟩)</div>
    <p class="note">z 为合相处的视向间距，β 为白矮星在双星 TESS 流量中的占比。μ 为恒星局部法线与视线夹角的余弦。上式用于解释各项，完整模型在主星盘上积分两幅像的放大率，并去掉落在不透明白矮星内的像。</p>
    <h2>用同一组不含主脉冲的轨道样本拆分峰值</h2>
    {
            table(
                "步骤|峰值或变化 / ppm|含义",
                [
                    ("均匀主星，透明透镜", "1,091", "含白矮星自身光度的稀释"),
                    ("加入白矮星面积遮挡", "918", "均匀星盘下的净增亮"),
                    ("加入二次临边昏暗", "+169", "过盘弦比盘面平均更亮"),
                    ("完整有限源积分再修正", "−1.16", "相对局部亮度近似"),
                    (
                        "最后的物理峰值",
                        ci("forecast", "peak_phys", 0),
                        "前合相留出预报",
                    ),
                    (
                        "完全取消遮挡",
                        ci("forecast", "peak_transparent", 0),
                        "同轨道与亮度分布的对照",
                    ),
                ],
            )
        }
    <p class="note">逐条轨道求差后取中位数，各列四舍五入后不必严格相加。保持临边昏暗不变时，不透明白矮星遮挡使峰值减少约 206 ppm。取消遮挡是诊断性极限。</p>
    <h2>为什么白矮星半径的影响最大？</h2>
    <p>在同一条轨道、同一颗主星和相同表面亮度下，仅将透镜的遮挡半径从 1.54 个地球半径换成留出预报值，局部近似的中心峰值增加约 <b>{
            aux.loc[
                ("forecast", "obstruction154"), "p50"
            ]:.0f} ppm</b>，68% 区间为 334–404 ppm。这项比较隔离了遮挡面积效应，不能将它再加到完整预测上。</p>
    <h2>能否只靠缩小主星提高振幅？</h2>
    <p>保持弦位置与其他物理量不变，按面积反推自由峰值所需的主星半径约 0.539 个太阳半径。无主脉冲拟合给出 {
            ci("forecast", "R1", 3)
        } 个太阳半径。明显缩小主星还会改变次食时长和绝对流量。该面积估算没有将实测噪声当成半径误差。</p>
    <aside>对 256 组位置进行独立数值积分，最大差异 0.29 ppm 以内。把曝光积分提高到每点 51 次，300 条样本的自由峰值变化均小于 1.4 ppm。两种数值误差都无法解释几百 ppm 的残差。</aside>""",
    )
    page(
        "04   /   SPECTRAL ENERGY",
        "标准双光球模型低估近紫外流量",
        f"""
    <p class="lead">光学和红外绝对流量约束主星面积。次食给出白矮星在 TESS 波段的贡献。再用远紫外定温后，近紫外仍缺约 118 μJy。</p>
    {image(plot_sed())}
    <p class="note">左图为 Gaia XP 九个波段、2MASS JHKₛ、WISE W1/W2 和 GALEX 两个通带。曲线连接各分量的宽带预测。右图分解近紫外和远紫外。额外项仅代表尚未归属的辐射。</p>
    {
            table(
                "观测量|实测|只允许两颗光球|允许额外近紫外",
                [
                    ("远紫外 / μJy", "19.62 ± 3.20", "23.45", "19.43"),
                    ("近紫外 / μJy", "200.54 ± 15.26", "110.23", "199.92"),
                    ("次食深度 / ppm", "3,632 ± 229", "3,987", "3,592"),
                    ("白矮星半径 / 地球半径", "待估计", "1.002", "0.910"),
                ],
                "compact",
            )
        }
    <p>表中紫外误差包含模型与非同时观测的误差下限。严格双光球模型把消光推到接近零仍低估近紫外。将纯氢大气换成纯氦，在固定质量、距离并留出近紫外的检验中，两者分别预报 75 和 71 μJy，仍明显偏低。</p>
    <p>反过来，仅用双光球拟合远、近紫外与光学红外，固定质量和距离，忽略次食，纯氢解预报约 14,300 ppm 的次食。该诊断的消光已触及上界。GALEX 的三个清洁历元还提示远紫外可能变化，故不能把全部紫外都确定地归给同一颗星。</p>
    <h2>为何与文献半径不同？</h2>
    <p>Motherway 等给出 SED 半径 1.54 ± 0.07 个地球半径。原研究在拟合 SED 时引入了食模型的半径和温度比约束，单独食解为约 1.30 个地球半径。本次直接拟合次食形状与通量，不再把由同一光变得到的半径用作独立观测。主解还允许非光球近紫外辐射。大气、通带处理和先验均有差异，不能据两组误差条直接计算排斥显著性。</p>""",
    )
    page(
        "05   /   CONTROLS",
        "增亮能否归因于星斑、邻星或基线？",
        f"""
    <p class="lead">换用不同孔径、拟合窗口和背景处理后，增亮保持为正。可靠的是合相附近反复增亮。超出物理预报的部分有多大，取决于如何估计相关噪声。</p>
    <h2>重复性与数据处理</h2>
    {
            table(
                "检验|前合相结果|可支持的判断",
                [
                    ("原参考模板，8 次", "1,544 ± 298 ppm", "8 次均为正"),
                    ("每次剔除一个有效扇区", "1,407–1,713 ppm", "未由单扇区主导"),
                    (
                        "3 / 5 / 9 / 13 像素孔径",
                        "1,759 / 1,544 / 1,533 / 1,553",
                        "小孔径有一定偏移",
                    ),
                    ("忽略稀释 / 加入质心与背景", "1,534 / 1,566 ppm", "改动很小"),
                    ("拟合局部直线，半窗 3–10 h", "1,522–1,585 ppm", "基本稳定"),
                    ("仅 ±3 h，改为二次基线", "1,080 ± 454 ppm", "短窗容易吸收信号"),
                    (
                        "排除两种合相后估计像素噪声",
                        "1,668 ppm",
                        "同时恢复次食 3,652 ppm",
                    ),
                ],
                "compact",
            )
        }
    <p class="note">上表的参考模板沿用首轮的星历与临边昏暗，便于逐项控制变量。二次基线项与主脉冲形状相关，不宜仅因残差较小而优先采用。</p>
    <h2>两种估计量对“异常”的支持有多大？</h2>
    <p>对每一条留出预报，用相同采样时刻计算有限源信号。把实测扇区的错相残差与预报随机配对 30,000 次。在九次和八次事件的像素差分中，达到或超过实测值的比例为 0.053% 和 0.49%。同窗孔径统计对应 1.59% 和 3.65%。两者的错相背景相关系数约 0.68。</p>
    <p>在考虑 50 分钟相关噪声、同时投影局部直线的光变似然中，沿物理模板的单侧残差概率为 {
            di.loc["forecast", "tail_one"]
            * 100:.1f}%。这几种检验使用了不同权重和噪声模型，错相窗口可复用，且目标已有报告。上述比例均不能解释为一次盲搜的假阳性率。</p>
    <h2>活动能贡献多少？</h2>
    <p>窗外拟合 2、4、8 阶轨道谐波，投影泄漏分别约 3、20、95 ppm。令冷斑温度为未覆盖区的 85%，透镜弦保持明亮。联合拟合给出覆盖率中位数 14%，主星半径增至 0.647 个太阳半径，净峰值升至 1,189 ppm。覆盖率对所取先验敏感。</p>
    <aside>平滑变化、简单稀释和少量暗斑难以解释全部偏差。仍应保留亮斑、短时活动、未分辨近邻和像素响应误差。已有两次 LAMOST 的 Hα 为吸收，不能排除其他时刻的活动。</aside>""",
    )
    page(
        "06   /   IDENTIFIABILITY",
        "自透镜能否独立给出白矮星质量和半径？",
        f"""
    <p class="lead">脉冲主要测量 2R<sub>E</sub>² − R₂²。加大引力放大或减小遮挡都能让脉冲更亮。仅凭现有光变，难以同时分开这两个量。</p>
    {image(plot_scan())}
    <p class="note">在不含主脉冲的 1,200 条后验样本上，每次只改变一个量，对光变似然取平均。青色带为其他数据给出的 68% 预报，橙色虚线为 1.54 个地球半径。横轴不是两次完整的物理重拟合。</p>
    <h2>一项一项放开</h2>
    <p><b>只改引力放大。</b> 保持实际轨道、遮挡与辐射不变，给引力项中的等效质量 0.4–2.7 个太阳质量均匀先验，得 1.465 [1.208, 1.730]，95% 区间 0.965–1.997。它覆盖动力学质量。该试验测放大强度，不能用来宣称伴星为中子星或超过白矮星质量极限。</p>
    <p><b>只改遮挡。</b> 在 0–2.4 个地球半径上给不透明半径均匀先验，保持引力质量及次食辐射不变。相对似然在零半径处最高，在 1.54 个地球半径处约为峰值的 3.9%。单侧 95% 上限为 <b>1.19 个地球半径</b>，随噪声、先验和轨道假设而变。零遮挡端没有给出真实半径为零的证据。</p>
    <h2>放宽主星质量先验的代价</h2>
    <p>主解的 RV 半振幅为 {ci("joint", "K", 3)} km/s，轨道倾角接近 90°。单线 RV 主要给出质量函数，Gaia 主要测量主星的光心运动。主解中两颗星的质量相关系数为 {di.loc["joint", "M1_M2"]:.4f}。将主星质量改为 0.38–1.20 个太阳质量的均匀先验，得到主星 {ci("weak", "M1", 3)}，白矮星 {ci("weak", "M2", 3)}。</p>
    <aside>宽先验解允许质量偏高、半径仍小的 K 星。它检验模型依赖，未强制主星符合恒星演化轨道。在宽质量先验下再移除前合相，伴星质量为 1.223 [1.094, 1.315] 个太阳质量。脉冲仅提供有限的额外信息。</aside>""",
    )
    page(
        "07   /   SENSITIVITY",
        "哪些假设决定了半径精度？",
        f"""
    {image(plot_masses())}
    <p class="note">细线与粗线分别为 95% 和 68% 后验区间，空心圆为中位数。几何试验保留主星 SED，固定微弱伴星对宽带的贡献，次食深度自由，半径仅影响遮挡和接触形状。该试验的半径下界由先验截断。</p>
    {
            table(
                "模型|质量 / 太阳质量|半径 / 地球半径|峰值 / ppm",
                [
                    line("joint", "联合主解"),
                    line("forecast", "留出前合相"),
                    line("weak", "放宽主星质量"),
                    line("uvfree", "两段紫外均可污染"),
                    line("noUV", "移除紫外"),
                    line("geometry", "半径只影响几何"),
                    line("inflated", "偏大半径先验"),
                    line("spot", "允许冷斑"),
                    line("red", "相关噪声振幅加倍"),
                ],
                "compact",
            )
        }
    <p class="note">峰值列为各模型的物理中心增亮，按中位数给出。各模型还保留了轨道参数和星历误差。表外三种检验为宽质量先验同时移除脉冲、严格双光球、加入同形额外增亮。</p>
    <h2>额外辐射和额外增亮是两个问题</h2>
    <p>当两个紫外波段均允许额外源时，白矮星温度变为 {
            ci("uvfree", "T2", 0)
        } K，半径的 95% 区间扩大至 0.855–1.435 个地球半径。若额外采用文献半径先验，可容纳约 7,742 K 的较冷白矮星，但需要补充几乎全部远紫外和约 180 μJy 近紫外。此模型仅为压力测试。</p>
    <p>允许同形额外峰值，给其 0 ± 700 ppm 高斯先验。相对单一物理脉冲的条件预测似然比约为 {
            math.exp(
                di.loc["forecast", "log_ratio_extra_over_physical"]
            ):.2f}。额外项的 95% 区间约 −167 到 +912 ppm。孔径数据没有要求加入新的发光机制。</p>""",
    )
    page(
        "08   /   NEXT TEST",
        "用一次紫外次食区分两种半径解释",
        f"""
    <p class="lead">若额外辐射在次食中不被遮挡，白矮星消失时的远紫外下降幅度最有区分力。同步测量近紫外和可见光可检验活动及入食时刻。</p>
    {
            table(
                "后验预测|远紫外下降|近紫外下降|白矮星温度",
                [
                    (
                        "主解，只有近紫外额外项",
                        "接近 100%",
                        "40% [36%, 46%]",
                        "11,610 K",
                    ),
                    ("两波段可有额外源", "28% [7%, 72%]", "30% [20%, 38%]", "10,609 K"),
                    (
                        "偏大半径先验，允许额外源",
                        "0.41% [0.18%, 1.10%]",
                        "8.6% [5.6%, 12.7%]",
                        "7,742 K",
                    ),
                ],
                "compact",
            )
        }
    <p>以上预测取完全遮挡，假定额外源稳定且位于白矮星之外。若辐射来自与白矮星共同被遮挡的热区，需改用分相位光谱。地面前合相优先考虑 2027 年 11 月 25 日北京时间 01:03–04:25 的冷湖窗口，中心约 02:35。采用短曝光和比较星，分色后检验增亮的颜色及质心。</p>
    <h2>联合似然与误差传播</h2>
    <p>使用 77 次 Gaia DR4 沿扫描天测、33 条 Gaia RVS 与 18 条地面 RV、6 组可用 TESS 像素时序。位置、自行与仪器零点被解析边缘化，联合采样视差、双星轨道及光度参数。用共同距离和消光将主星 CK04 与白矮星 Montréal 纯氢表面通量投影到各通带，按质量和自由半径更新表面重力。G 通量比修正光心，TESS 通量比决定次食和主脉冲稀释。</p>
    <p>主星温度先验 4,403 ± 130 K，固定 [Fe/H] = −0.081。E(B−V) 在 0–0.054 均匀，二次临边系数分别为 0.48 ± 0.10、0.16 ± 0.10，并限定向边缘单调变暗。白矮星半径在 0.003–0.024 个太阳半径均匀，温度通常为 7,000–25,000 K。近、远紫外额外项采用尺度 150、15 μJy 的半高斯先验，仅在对应模型启用。光学通量比加入 5% 标定误差。</p>
    <p>每个模型两套独立初值，各 52 个游走者、5,200 步，保留后半段。主解有效样本量估算约 {
            di.loc["joint", "ess_est"]:,.0f}，全组最低约 {
            di.ess_est.min():,.0f}。两套初值的质量和半径均值差均小于 0.14 个后验标准差。降采样与模型边界可能遗漏弱模式。所有区间均以所列模型为条件。</p>
    <h2>数据、程序与出处</h2>
    <p class="note"><a href="{url}">联合拟合源码与复算说明</a>　·　<a href="{
            url
        }/results">结果表</a>　·　<a href="{url}/activity">像素与活动</a>　·　<a href="{
            url
        }/sed">SED 数据与误差</a>　·　<a href="{url}/lens">数值验证</a><br>
    <a href="https://arxiv.org/abs/2601.14378">Motherway 等，2026，AJ 171, 159</a>　·　<a href="https://doi.org/10.5281/zenodo.25403884">Jimenez Alba，2026</a>　·　<a href="https://arxiv.org/abs/astro-ph/0303457">Agol，2003</a>　·　<a href="https://www.astro.umontreal.ca/~bergeron/CoolingModels/">Montréal 大气表</a>。ESA / Gaia / DPAC、TESS、MAST、GALEX、2MASS、WISE、APOGEE、NEID、LAMOST 资料沿用后附双目标报告。具体版本与使用说明见各模块。</p>""",
    )
    text = (
        '<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><title>TIC 63082902｜白矮星质量、半径与自透镜偏差</title><style>'
        + css
        + "</style></head><body>"
    )
    for i, (tag, title, contents) in enumerate(pages, 1):
        text += f"<section><header><span>{tag}</span>GAIA DR4　 /　 WHITE DWARF MASS AND RADIUS</header><main><h1>{title}</h1>{contents}</main><footer><span>{i:02d}　 /　 08</span>双星自透镜　　 /　　 TIC 63082902　　 ·　　 2026.12.23</footer></section>"
    return HTML(string=text + "</body></html>").render()


def render(main, old, dest):
    doc = fitz.open(stream=main, filetype="pdf")
    assert len(doc) == 8
    with fitz.open(old) as previous:
        assert len(previous) in [17, 18]
        toc = [
            [1, "TIC 63082902 的质量、半径与自透镜", 1],
            [2, "时间窗口与有限源", 2],
            [2, "紫外与活动", 4],
            [2, "独立性与模型比较", 6],
            [2, "差分观测与方法", 8],
        ]
        toc += [[t[0], t[1], t[2] + 8] for t in previous.get_toc()]
        doc.insert_pdf(previous)
        doc.set_toc(toc)
    doc.set_metadata(
        dict(
            title="TIC 63082902 的白矮星质量、半径与自透镜",
            subject="Gaia DR4、TESS、紫外与双星能谱联合后验",
        )
    )
    doc.save(dest, garbage=4, deflate=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prior", type=Path)
    ap.add_argument("--output", type=Path, default=here.parents[1] / "study.pdf")
    ap.add_argument("--appendix", action="store_true")
    ap.add_argument("--second", nargs=2, type=Path)
    args = ap.parse_args()
    pages = build()
    assert len(pages.pages) == 8
    for i, p in enumerate(pages.pages, 1):
        y = max(
            x.position_y + x.height
            for x in p._page_box.descendants()
            if x.element_tag == "main"
        )
        print(i, round(y))
    part = pages.write_pdf()
    with tempfile.TemporaryDirectory() as tmp:
        if args.prior is None:
            args.prior = Path(tmp) / "archive.pdf"
            subprocess.run(
                [
                    sys.executable,
                    str(here.parent / "pair_report.py"),
                    "--output",
                    str(args.prior),
                ]
                + (["--appendix"] if args.appendix else []),
                check=True,
            )
        render(part, args.prior, args.output)
        if args.second:
            render(part, *args.second)
