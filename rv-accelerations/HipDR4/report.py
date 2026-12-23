"""Rebuild the Chinese report from collect.py, export.py, figures.py and previous_report.pdf."""
from pathlib import Path
import os,json,glob
import pandas as pd,numpy as np
import fitz
from weasyprint import HTML
from export import data
z,d=data();s=z[z.strict];N=len(z)
cut=pd.read_csv('results/cuts.csv',index_col=0)
w=pd.read_csv('results/watch.csv')
prior=pd.read_csv('phot/priors.csv')
p=pd.read_csv('parent.csv',index_col=0)
h=pd.read_csv('phot/hosts.csv',index_col=0)
kv=pd.read_csv('knownbin/known.csv',index_col=0)
ex=pd.read_csv('results/catalog_comparison.csv',index_col=0)
fr=json.load(open('frame.json'))
rv=pd.read_csv('vel/coverage.csv',index_col=0)
rvlim=pd.read_csv('vel/limits_summary.csv')
def n(x):return f'{int(x):,}'
def pct(a,b):return f'{100*a/max(b,1):.1f}%'
def tab(cols,body,kind=''):
 return '<table class="'+kind+'"><thead><tr>'+''.join('<th>'+str(a)+'</th>' for a in cols)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+str(a)+'</td>' for a in row)+'</tr>' for row in body)+'</tbody></table>'
def img(path):return f'<img src="figures/{path}.png" class="chart">'
def vec(x):return '，'.join(f'{a:+.3f}'.replace('-','−') for a in x)
def q(x,p=.5):return x.quantile(p)
def f(v,k=2):return ('—' if not np.isfinite(v) else f'{v:.{k}f}')
def ns(a):return n(a.sum())
def pair(t):return (int((t.Mdark<13).sum()),int(t.Mdark.between(13,80,inclusive='left').sum()))
pages=[]
def page(section,title,body):
 k=len(pages)+1
 pages.append(f'''<section><header><b>GAIA DR4　 /　 NSS</b> <span>HIPPARCOS　＋　GAIA　＋　RV</span><strong>{k:02d}　{section}</strong></header><h1>{title}</h1>{body}<footer><b>加速度源联合轨道分析　 ·　 2026.12.23</b><span>源级统计　 /　 J2017.5</span><strong>{k:02d}　 /　 09</strong></footer></section>''')
css="""
@page{size:A4;margin:0}
*{box-sizing:border-box}
body,html{margin:0;padding:0;color:#172f42;background:#fff;font:14px/1.57 "Liberation Sans","Noto Sans CJK SC",sans-serif}
section{width:210mm;height:296.8mm;position:relative;break-after:page;padding:12mm 15.5mm 14mm 15.5mm}
section:last-child{break-after:auto}
header,footer{display:flex;align-items:center;justify-content:space-between;color:#416076;font-size:11px;line-height:1.3}
header{border-top:4px solid #12394c;padding:12px 0 13px;border-bottom:1px solid #cbdde1;letter-spacing:1px}
header b{color:#007873;font-size:13px} header strong,footer strong{color:#10354a}
footer{position:absolute;bottom:9mm;left:15.5mm;right:15.5mm;border-top:1px solid #b8cdd5;padding-top:9px;font-size:10.5px}
h1{font-size:26.5px;line-height:1.35;letter-spacing:-.4px;margin:22px 0 13px;color:#11364b}
h2{font-size:17px;line-height:1.4;color:#006d68;margin:18px 0 7px}
p{margin:6px 0 9px;text-align:justify} .small,.note{font-size:12.1px;color:#415d6c;line-height:1.58}
.lead{font-size:15.8px;line-height:1.62;margin:0 0 14px}
.box{margin:11px 0;padding:11px 14px;border-left:3px solid #00857c;background:#edf7f5;font-size:13.8px;line-height:1.6}
.warn{border-color:#c5783f;background:#fff5e9}
b{color:#113951}a{color:#006d68;text-decoration:none;border-bottom:1px solid #b4cecc}
table{border-collapse:collapse;width:100%;font-size:12.7px;line-height:1.45;margin:8px 0 11px;font-variant-numeric:tabular-nums}
td,th{padding:6.6px 6px;text-align:right;border-bottom:1px solid #dce6eb}
th{background:#193d53;color:white;font-weight:600}
td:first-child,th:first-child{text-align:left}
tr:nth-child(even) td{background:#f2f7f9}
table.tight{font-size:12.2px}
table.tight td,table.tight th{padding:5px 4.5px}
table.left td:last-child,table.left th:last-child{text-align:left;padding-left:14px}
table.results tr:last-child td{color:#006f66;border-bottom:1.4px solid #00857c;font-weight:bold;background:#e5f3f0}
.stats{display:flex;gap:9px;margin:14px 0}
.stat{background:#eff5f6;border-top:2.5px solid #007871;padding:11px 12px 12px;flex:1}
.stat strong{display:block;color:#12394c;line-height:1.2;font-size:30px;letter-spacing:-.5px}.stat span{font-size:12.6px;display:block;margin-top:4px}
.chart{display:block;width:100%;height:auto;margin:9px auto 5px}
.sub{font-size:12.5px;color:#416276;margin-top:2px}
.code{font:12px "DejaVu Sans Mono",monospace;color:#184b61}
"""
np0,nb0=pair(s);wp,wb=pair(w);c=s[s.strict_curved];wd=w[w.compact]
subclean=d[d['sub']]; low=d[d.sub_follow]
ot=z[z.joint&z.stable]
sp=s[s.no_kepler]
report_title=f'{n(N)} 颗加速度星的 5–50 年联合轨道'
page('主要结果',report_title,f"""
<p class="lead">同时拟合 Hipparcos 单次扫描、Gaia DR4 逐历元沿扫描天测与多仪器视向速度，<b>{n(len(s))} 颗</b>通过本次完整轨道筛选，占母样本 {pct(len(s),N)}。其中 {n(len(sp))} 颗在标准 NSS 轨道表与 OpenOrbit v2.4 中均无轨道记录。</p>
<div class="stats"><div class="stat"><strong>{n(len(s))}</strong><span>严格联合轨道候选</span></div><div class="stat"><strong>{n(len(c))}</strong><span>RV 单独也支持曲率</span></div><div class="stat"><strong>{n(s.secure_sub.sum())}</strong><span>新增亚恒星完整解</span></div></div>
<div class="box"><b>亚恒星伴星的证据边界</b>　严格样本按暗伴星假设估算，最低质量为 {s.Mdark.min():.1f} M<sub>J</sub>。加入 HIRES 和 HARPS 后，去重得到 <b>303 颗</b>，其中 4 颗亚恒星质量伴星均已有记录。13 颗条件候选经复核保留 11 颗，优先 5 颗，见第 8 页。</div>
<h2>周期和质量分布</h2>{img('periods')}
<p class="note">左图各柱的数字是本次严格解总数，深绿色是两表均缺失的子集，分箱宽度不等。右图仅画出有主星质量估计的解。空心菱形是待验证目标，横线为 13 和 80 M<sub>J</sub>。两图均为补充高精度 RV 之前的结果。</p>
<h2>如何解读新增量</h2>
{tab(['样本','完整候选','有 RV 曲率','未在扩展核查中命中'],[[a,n(len(g)),ns(g.strict_curved),ns(g.unlisted)] for a,g in [('全部严格解',s),('NSS 与 OpenOrbit 双表遗漏',sp),('至少一张轨道表已收录',s[~s.no_kepler])]])}
<p class="small">“完整”在本报告中指单开普勒模型的周期、形状、空间取向、相位和两个振幅均达到下文的检验标准。计数是源数，并未独立证明每个系统只有一个伴星。已有轨道和新候选均应结合文献及独立观测复核。末尾附上 12 月 22 日的原始交叉匹配报告，旧样本与本次有重叠，不能相加。</p>""")
page('观测与校准','从 337 万个加速度源到逐历元数据',f"""
<p class="lead">沿用前次交叉匹配。主表和补充表共 3,372,835 个不同源，剔除被替代解后保留 3,361,800 个。与 Hipparcos 可靠匹配的 10,550 个源中，10,307 个有至少一条合格的单线 RV 或地面巡天 RV。本次逐一处理这组固定的源。</p>
{tab(['观测','源数','观测量','进入拟合的方式'],[
 ['Hipparcos IAD','10,307','1,187,675 次扫描','重建沿扫描位置并转换切平面'],
 ['Gaia DR4 AL',n(N),n(z.ng.sum())+' 次过境','CCD 加权合并，逐过境保留方向'],
 ['Gaia DR4 RV','10,274','379,591 次','按 DPAC 离群标记清洗'],
 ['APOGEE DR17','384','1,229 次','独立拟合三个设备零点'],
 ['LAMOST DR12','—','1,377 次','低分辨率 972 次，中分辨率 405 次'],
 ['全部 RV 严格质控','10,292','382,197 次','10,241 个源有仪器内差分信息']],'left')}
<p class="note">Gaia RV 的源数按合格层列出。LAMOST 两种分辨率分别覆盖 688 与 194 颗星，存在重叠。15 颗质控后无速度的目标仅用原始合格值定位试解，另 51 颗消去零点后无速度变化约束，均不计入完整候选。</p>
<h2>两套天测的重建</h2>
<p>Hipparcos 使用 2014 Java 版，按原解恢复视差、自行和高阶项并校正拒绝记录错位。10,284 个源通过原解复算，另 11 个复算不足、12 个改用 1997 版，统一降级。Gaia 从原始 CCD 出发，剔除混光、多峰和未知标志，保留至少 3 个合格 AF CCD。采用亮星 gate 4 规则、误差重标定与视场模板。逐源再用三阶模型检出极端残差，额外移除 {ns(z.nclip)} 次过境。</p>
<h2>独立参考星给出的刚体旋转</h2>
{tab(['G 星等','参考星数','1991.25 取向（mas）','自旋（mas/年）'],[[name,n(fr[k]['n']),vec(fr[k]['orientation_mas']),vec(fr[k]['spin_masyr'])] for k,name in [('bright','G < 6'),('mid','6 至 8.5'),('faint','G > 8.5'),('all','合计')]],'tight')}
<p>矢量按 ICRS 的 X、Y、Z 顺序。对未进入目标样本的 {n(fr['all']['n'])} 颗参考星反向传播 Gaia 位置，鲁棒拟合 Hipparcos 减 Gaia 的位置差、自行差。主拟合扣除分星等的取向、自旋和视差中位偏差。全天分区刀切法得到全体自旋误差 ({vec(fr['all']['spin_masyr_err'])}) mas/年。</p>
<p class="small">视向速度取同一目标 Gaia 有效 RV 的中位数，缺测时取地面中位数。对两套天测作一阶透视校正，对 RV 消去横向运动的长期漂移。26.25 年间的透视位置修正中位数为 {z.persp_mas.abs().median():.3f} mas，最大值为 {z.persp_mas.abs().max():.2f} mas。高速近星仍需用质心速度迭代验证。</p>""")
def stage(name,desc):
 r=cut.loc[name];return [desc,n(r.n),n(r.no_kepler),n(r.unlisted)]
page('判据与计数','哪些解能够同时约束轨道和 RV 振幅',f"""
<p>先让光心半长轴和 RV 半振幅 K 独立变化。共享周期 P、偏心率 e、倾角 i、升交点 Ω、近心点角 ω 和 J2017.5 平近点角。线性消去位置、视差、自行、Gaia 视场模板、Hipparcos 偏移与漂移及各 RV 零点。初次搜索不使用已有轨道周期。</p>
{tab(['逐步施加的条件','保留源数','双表遗漏','扩展未命中'],[stage(k,a) for k,a in [('parent','固定母样本'),('coverage','天测与 RV 覆盖达标'),('period','最佳周期落入 5–50 年'),('shape','天测显著，轨道形状和方向受限'),('unique','初次备选周期比较通过'),('joint','RV 振幅显著且残差合格'),('sensitivity','八项扰动下保持稳定'),('veto_pass','排除污染警告和视差冲突'),('profile','加密周期扫描仍通过'),('strict','重采样和振幅相容性均通过')]],'results')}
<h2>判据为本次工作定义，便于按其他阈值重算</h2>
<p class="small"><b>覆盖及形状</b>　Hipparcos 严格标记，Hipparcos 和 Gaia 各 ≥20 次。RV 跨度 ≥3 年，观测数减零点数 ≥8。P、光心半长轴的局部相对误差分别低于 15%、30%。e &lt; 0.95，σ(e) &lt; 0.20，σ(i) &lt; 20°，σ(Ω) &lt; 30°，σ(M₀+ω) &lt; 40°。要求 σ(ω) &lt; 45° 或 e+σ(e) &lt; 0.25，近圆轨道采用相位组合。</p>
<p class="small"><b>统计量</b>　两套天测的约化残差统计量均 &lt;3，RV &lt;4。天测相对无轨道模型的缩放 Δχ² ≥100，RV 相对各仪器常数 ≥25，且 K/σ(K) ≥3、K &lt;150 km/s。各数据集的方差只上调，竞争解差值以最大残差方差缩放。RV 对线性趋势再改善 ≥9 的 {n(len(c))} 个源单列为有曲率的子样本。</p>
<p class="small"><b>多峰检验</b>　允许在 1.8–100 年范围优化。对初选解补做至少 80 个固定周期的轮廓搜索，含已知周期与两侧边界。P 比值在 [1/1.2, 1.2] 外的最优解须差 ≥9，重新放开周期后改善不得超过 4。此门槛用来筛查别名，不是全局假警率。</p>
<div class="box"><b>完整解中的独立证据</b>　{n(len(s)-len(c))} 个严格解靠天测给出大部分轨道形状，RV 以斜率为主。需要 RV 独立检出曲率时，应使用 {n(len(c))} 个源的子样本，其中 {ns(c.no_kepler)} 个为双表遗漏。</div>""")
se=s[s.cat_period.notna()]
kset=s.index.intersection(ex.index)
data_cmp=ex.loc[kset]
page('稳健性','早期天测改变了多少周期判断',f"""
<p class="lead">去掉全部 Hipparcos 扫描后，在 {n(len(s))} 个严格解中，只有 <b>{ns(s.nohip_same)} 个</b>仍满足形状、周期分离和 RV 振幅标准，并回到原周期的 ±20% 内。这个试验条件于已经通过联合检验的源，不能直接外推到全天样本。</p>
<h2>参考架和历元删减检验</h2>
{tab(['相对基准轨道的 |ΔP| / P','中位数','第 90 百分位','最大值'],[[desc,*[f'{100*val:.3f}%' for val in (s[key].median(),q(s[key],.90),s[key].max())]] for key,desc in [('frame_dP','不校正取向、自旋与视差差异'),('global_dP','统一使用全天参考架'),('persp_dP','关闭透视校正'),('noise_dP','放大 Hipparcos 系统误差'),('AL_dP','删除最早或最晚 12% 的 Gaia 天测'),('RV_dP','删除最早或最晚约 15% 的 RV')]])}
<p>在各自主解附近分别重拟合八次。要求所有试验中周期变化 &lt;15%、倾角变化 &lt;15°、偏心率变化 &lt;0.20、K 变化 &lt;50%。Hipparcos 位置、漂移先验宽度为 1 mas、0.22 mas/年，扫描误差另加 0.6 mas；放大试验将位置和扫描项均改为 2.16 mas。</p>
<h2>重采样与外部周期核验</h2>
<p>按天测任务和观测日对残差分组，同日 RV 使用同一个随机符号，重新抽取四个参考架先验残差。每次用主解及最多三个竞争解重新优化。自由 K 做 40 次，严格解要求至少 36 次回到基准周期的 1/1.2–1.2 倍。低质量分支另做 96 次。这是条件稳定性检验，不能当作后验概率。</p>
<div class="box warn"><b>已发表周期存在分歧。</b>　严格解中有 {n(len(se))} 颗在 NSS、OpenOrbit、Gaia 其他 RV 表或 NASA 具有 5–50 年周期。取最接近的一条，{ns(se.period10)} 颗相差 &lt;10%，{n(len(se)-se.period10.sum())} 颗不满足。多星系统可能比较了不同分量，个别文献解也可能是短弧别名。本报告保留冲突标记，不能据此宣称旧解有误。</div>
<p class="small">另把 Gaia 三阶天测解及完整协方差投影到开普勒模型作独立复算，适用 10,304 颗 JerkColour 源。未把星表和逐历元位置同时放入似然。对 {n(len(data_cmp))} 个可比较的严格解，近似星表拟合与逐历元拟合的周期相对差中位数为 {100*data_cmp.diff_P.median():.2f}%，{int((data_cmp.diff_P>.2).sum())} 个相差超过 20%。真实扫描时刻和方向不可忽略。</p>
<p class="note">表中统计均条件于通过筛选的解，因此不反映被淘汰目标的系统误差。每源的初始与加密搜索、局部误差、备选周期及去 Hipparcos 后的结果均可在代码包中核查。</p>""".replace('；','。'))
x=joint_examples=s[s.unlisted&s.strict_curved].sort_values('gap_profile',ascending=False).head(5)
h1=z[z.hip==66586].iloc[0];h2=d[d.hip==62350].iloc[0]
page('实例与拟合图','同样有天测加速度，RV 能区分哪些解',f"""
<h2>HIP 66586　两表遗漏，严格联合解</h2>
{img('HIP66586')}
<p>拟合周期 {h1.P:.2f} ± {h1.eP:.2f} 年，e = {h1.e:.3f}，i = {h1.inc:.1f}°，光心半长轴 {h1.a0:.2f} mas。K = {h1.K:.2f} ± {h1.eK:.2f} km/s。去掉 Hipparcos 后最佳周期变为 {h1.nohip_P:.2f} 年，备选周期的 Δχ² 降为 {h1.nohip_gap:.2f}。联合拟合把周期差异拉开到 {h1.gap_profile:.1f}。</p>
<h2>HIP 62350　冷巨行星质量的待验证目标</h2>
{img('HIP62350')}
<p>图中橙线采用暗伴星限制。模型给出 {h2.P:.2f} 年和 {h2.Mdark:.1f} M<sub>J</sub>，K 约 {1000*h2.K:.0f} m/s。放开振幅后实测 K 为 {1000*h2.free_K:.0f} ± {1000*h2.free_eK:.0f} m/s，{h2.alt_profile:.2f} 年的竞争解差值只有 {h2.gap_profile:.2f}。该源值得追加高精度 RV，现阶段无法确定质量。</p>
<p class="note">左列为各仪器减去独立零点及透视漂移后的速度，曲线仅画在观测时段附近。右列每一点都固定周期并重拟合其余参数，Δχ² 高于 35 的值截断显示，水平虚线为 9，竖虚线为采用的周期。</p>
<h2>两表遗漏且 RV 有曲率的示例</h2>
{tab(['HIP','P（年）','e','i（°）','Ω（°）','ω（°）','a₀（mas）','K（km/s）'],[[int(b.hip),f(b.P),f(b.e,3),f(b.inc,1),f(b.node,1),f(b.omega,1),f(b.a0),f(b.K)] for b in x.itertuples()],'tight')}
<p class="note">示例按竞争解差异排序。近圆轨道的 ω 和近心点时刻可强相关，应使用表中 M₀ 与 ω 的组合核查相位。</p>""")
new=z[z.clean&z.no_prior_known];dnew=d[d.clean&d.no_prior_known]
def mr(t):
 a,b=pair(t);return [n(len(t)),n(a),n(b)]
def watchtable(rows):
 return tab(['HIP','P（年）','e','i（°）','质量及范围（Mⱼ）','K₀','K 自由值','P 备选','Δχ²'],[[int(b.hip),f(b.P),f(b.e),f(b.inc,1),f'{b.Mdark:.1f} [{b.Mlow:.1f}, {b.Mhigh:.1f}]',f'{b.K*1000:.0f}',f'{b.free_K*1000:.0f} ± {b.free_eK*1000:.0f}',f(b.alt_profile),f(b.gap_profile)] for b in rows.itertuples()],'tight')
wp0=w[w.Mdark<13];wb0=w[w.Mdark>=13]
display=pd.concat([wp0.head(4),wb0.head(max(4,8-min(len(wp0),4)))])
page('低质量分支','冷巨行星和褐矮星还差哪一步',f"""
<p class="lead">设次星对 G 波段光通量的贡献可忽略，用天测轨道和视差预测 RV 振幅。{n(len(w))} 颗在此假设下进入初步复核表，其中 {wp} 颗低于 13 M<sub>J</sub>，{wb} 颗处于 13–80 M<sub>J</sub>。这些只是条件质量范围，不用作发生率估计。</p>
{tab(['从主星和目录筛选到复核表','所有源','低于 13','13 至 80'],[
 ['暗伴星模型，主星及扩展 Gaia/NASA 核查通过，P 在区间内',*mr(dnew[dnew.in_band])],
 ['再要求形状初步受限及残差合格，筛出亚恒星量级',*mr(low)],
 ['排除文献警告并要求两模型相容且对扰动稳定',*mr(w)],
 ['其中重采样周期稳定且质量多落在 80 以下',*mr(wd)]],'tight')}
<h2>主样本的条件估计与备选周期</h2>
{watchtable(display)}
<p class="note">按质量分两组，各组优先列出重采样较稳定、竞争周期分离较好的目标，完整列表见 watch.csv。K₀ 为暗伴星模型给出的半振幅，K 自由值来自解除该限制的拟合，均为 m/s。备选周期单位为年。质量范围合并主星取值上下界和局部轨道误差，未包含其他周期模式，不能解读成置信区间。</p>
<h2>质量取决于光心与质心的差别</h2>
<p>若 q 是质量比，β 是伴星在 G 波段的光通量占比，光心半长轴满足 a₀/ϖ = a<sub>rel</sub> |q/(1+q) − β|。当两个分量几乎等亮时，光心信号与混合光谱的 RV 振幅都可能很小。采用 G、BP−RP 和可用的 B−V，网格检验 q = 0.8–1 的主序双星，并允许混合 RV 从零到主星的真实振幅。</p>
<div class="box"><b>{n(len(wd))} 颗在条件模型下相对稳定。</b>　在 96 次按日重采样中，要求 ≥70% 回到原周期附近，且 ≥80% 给出低于 80 M<sub>J</sub> 的估值。另加历史 RV 后有两颗降级，详见第 8 页。</div>""".replace('Mⱼ','M<sub>J</sub>'))
def limits(mass):
 t=rvlim[(rvlim.group=='clean_new')&(rvlim.mass_mj==mass)&(rvlim.baseline=='const')].set_index('period_yr')
 return [str(mass)+' M<sub>J</sub>']+[int(t.loc[a,'best']) for a in (5,10,20,50)]
b1=d[d.hip.eq(3850)].iloc[0];b2=d[d.hip.eq(106931)].iloc[0]
page('污染与灵敏度','怎样区分目录遗漏、质量误判和新目标',f"""
<p>10,307 颗中，1,073 颗有标准 NSS 轨道，579 颗有 OpenOrbit 记录，两表重叠 {ns(h.nss_kepler&h.openorbit)} 颗。两条只含脉动和趋势的 PulsationTrendSB1 已从轨道命中中扣除。保留所有质量等级的 OpenOrbit 命中，以减少重复报告。</p>
{tab(['目录排除条件','剩余源数','主星筛选合格'],[[t,ns(v),ns(v&h.clean_host)] for t,v in [('无标准 NSS 轨道且无 OpenOrbit',h.no_kepler),('进一步剔除 Gaia 其他轨道、ASOI 与分辨双星等',h.no_prior_strict),('进一步剔除 NASA 已知行星宿主',h.no_prior_known),('进一步剔除 SB9、ORB6、歧义和已核查文献',h.no_prior_known&~kv.known_any&~kv.check_any&~h.hip.isin([3850,106931]))]])}
<p>688 个源有可核查的 Gaia 双线速度，其中 68 个触发近等质量警告，32 个在三种误差底下均触发。母样本中有 {ns(z.twin_warn)} 个颜色星等警告，{ns(z.spec_warn)} 个光谱警告，{ns(z.blend_warn)} 个混光或邻星警告，彼此重叠。{ns(z.twin_scope)} 个源适用定量双星测光检验，其中 {ns(z.twin_possible)} 个允许近等质量解释。对演化星无法用这套主序模型排除全部亮伴星。</p>
<h2>两颗已经有独立证据的反例</h2>
<p><b>HIP 3850 / HD 4747 B</b>　两表遗漏。暗伴星分支给出 {b1.P:.1f} 年、{b1.Mdark:.1f} M<sub>J</sub>，竞争解差值仅 {b1.gap_profile:.1f}。已有高精度速度和成像测量，Brandt 等（2019）得到约 66.3 M<sub>J</sub>。在短弧上采用单一最优模式会低估质量。</p>
<p><b>HIP 106931 / HD 205891</b>　拟合的条件质量为 {b2.Mdark:.1f} M<sub>J</sub>。已有长期 RV 趋势和约 0.085 M<sub>☉</sub> 的直接成像伴星记录，因此排除在新目标之外。</p>
<h2>现有 RV 能测到哪些信号</h2>
{tab(['假设质量','5 年','10 年','20 年','50 年'],[limits(v) for v in [5,13,30,80]],'tight')}
<p class="note">分母为通过主星筛选且无上述 Gaia 和 NASA 先验的 970 颗。按各源真实时间、误差及仪器零点，求侧视圆轨道最有利相位下期望信噪比 ≥5 的源数。此表只描述该轨道假设下的 RV 灵敏度上限，未模拟偏心轨道、活动或抽样选择，不代表检出数。主星质量与 86 颗 NASA 参照星比较，绝对相对差中位数约 4.6%。</p>""")
rvx=pd.read_csv('spectra/rvtest.csv')
rvx=rvx[rvx.extra_pass]
subx=rvx[rvx.Mdark<80].sort_values('Mdark')
tot=pd.read_csv('results/union.csv')
bd=pd.read_csv('spectra/darktest.csv',index_col='hip')
page('高精度 RV','高精度历史速度补回了 9 个完整轨道',f"""
<p class="lead">在统一母样本完成后，按唯一 HD 编号另查 LCES Keck/HIRES 与 HARPS RVBank。280 个源有可用的历史速度，196 个源达到仪器夜和跨度要求。加入这些数据后 11 颗通过检验，其中 2 颗与原有 294 颗重叠。两组去重后共有 <b>303 个完整轨道候选，263 个属于双表遗漏</b>。</p>
<h2>四颗亚恒星质量伴星均已有独立记录</h2>
{tab(['HIP','HD','P（年）','e','i（°）','K（m/s）','光心估值','联立估值'],[[int(b.hip),int(b.hd),f(b.P),f(b.e),f(b.inc,1),f(b.K*1000,1),f(b.Mdark),f(bd.loc[b.hip,'Mdark'])] for b in subx.itertuples()])}
<p class="note">两列质量单位均为 M<sub>J</sub>。光心估值来自自由 K 解，联立估值进一步按暗伴星关系固定振幅比例。三个行星质量宿主均命中 NASA；HIP 3850 为成像褐矮星。四颗都在标准 NSS 轨道表与 OpenOrbit 之外。用新增速度恢复已知伴星，验证了这条搜索路线的价值。</p>
<h2>修订待验证名单</h2>
<p><b>HIP 30729</b>　8 条 HARPS 测量在约 5 天内变化约 66 m/s，远快于 5.51 年试解的预期变化，优先检查短周期伴星、活动和仪器异常。<b>HIP 79619</b>　34 个 Keck 仪器夜使最佳周期从约 30 年移至 16.97 年，自由 K 为 0.18 km/s，而光心预测约 0.52 km/s。强制两者相容后周期触及 100 年上界。上述两颗先从优先名单移出。</p>
<div class="box"><b>保留 11 个待验证目标，优先 5 个。</b>　其余目标仍需更长基线。表内 K₀ 是按暗伴星比例估计的半振幅，末列是在所选轨道下从 2027 年初至 2031 年初的速度极差。这些条件预测仅供选择目标。</div>
{tab(['HIP','P（年）','质量（M<sub>J</sub>）','备选 P（年）','K₀（m/s）','速度极差（m/s）'],[[int(b.hip),f(b.P),f(b.Mdark,1),f(b.alt_profile),f(b.K*1000,0),f(b.model_rv_range_ms,0)] for b in w[w.recommend].itertuples()],'tight')}
<p class="small">附加速度按仪器分夜合并，至少 8 个仪器夜，跨度 ≥3 年，至少一套设备有 5 夜。为设备改造前后分别拟合零点，误差底从 5 提至 15 m/s 时要求周期变化 &lt;15%。补充数据仅按唯一 HD 名称交叉，不是完整的高精度速度普查。数据来自 <a href="https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/153/208">Butler 等（2017）</a> 与 <a href="https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/636/A74">Trifonov 等（2020）</a>。逐源结果见 spectra/rvtest.csv 和 results/union.csv。</p>""".replace('；','。'))

def oldrow(hip):
 q=z[z.hip==hip];e=d[d.hip==hip]
 if not len(q):return [hip]+['—']*5
 a=q.iloc[0]
 return [hip,f(a.P),f(a.e),f(a.inc,1),f'{a.K:.2f} ± {a.eK:.2f}',f(a.Mdark,1)]
page('方法与复现','使用逐源结果时需要保留的边界',f"""
<h2>回查上一轮的两个案例</h2>
{tab(['HIP','自由 P（年）','e','i（°）','K（km/s）','暗伴星估值（M<sub>J</sub>）'],[oldrow(k) for k in [59156,63833]])}
<p>上表给出无外部周期先验的单轨道试解。两颗均未通过严格门槛。HIP 59156 需结合已发表的轨道记录复核。HIP 63833 有多周期记录，单开普勒拟合不能替代多伴星模型。</p>
<h2>最接近质量边界的严格解</h2>
<p><b>HIP 44821</b>　周期 10.91 年，按光心推算约 91.0 M<sub>J</sub>，局部敏感范围为 78.1–105.2 M<sub>J</sub>，跨越褐矮星质量上界。该源归入边界复核对象，未计入亚恒星完整解。</p><h2>如何复核同一条记录</h2><p><b>1　定位。</b>　按 HIP 或文本 Gaia_DR4_ID 打开 Hipparcos_DR4_10307.csv。筛选 any_complete 得到去重的 303 颗，use_ 开头的列为采用的参数。strict 标识统一母样本的 294 颗，recommend 标识 5 颗优先复核星。status 为 unresolved 或 outside_5_50 的参数只用于诊断。</p>
<p><b>2　检查竞争解。</b>　代码包内 HipDR4/results 的 joint.parquet 给出自由振幅解，constrained.parquet 给出暗伴星分支。查看 gap_profile、alt_profile 和同夜重采样 bP20。watch.csv 列出候选及从 2027 到 2031 年初的条件 RV 变化，未对周期和节点不确定性积分，不可直接作为确定星历。</p>
<p><b>3　重新计算。</b>　HipDR4 内含归算天测、分仪器 RV、控制星、轨道程序和验证脚本。使用 64 位整数读入编号。每颗星先独立扫描，再用加密起点复查临界解。严格解还要求 K 与光心预测值在合并误差 3 倍内，加入 5% 模型项，且 SB9 无第二分量振幅警告。</p>
<div class="box warn"><b>解释限制</b>　所有计数均以固定母样本、单开普勒模型和本次阈值为条件。未作全局多伴星后验采样、发生率校正或全体目标的完整文献穷举。部分目标受吸积、脉动、光谱混合或长期系统误差影响。SB9 快照未含 SBX 最新补录。母样本选择偏向明亮、可测速度和有明显天测曲率的恒星。</div>
<h2>数据和参考方法</h2>
<p class="small"><a href="https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_astrobin/ssec_cu4nss_astrobin_models.html">ESA / Gaia / DPAC，DR4 天测模型</a>　·　<a href="https://gaia.aip.de/cms/services/data-delivery-service">Gaia@AIP Data Delivery</a>　·　<a href="https://flathub.flatironinstitute.org/gaiadr4">Flatiron / Bhumi</a>　·　<a href="https://www.cosmos.esa.int/web/hipparcos/hipparcos-2">Hipparcos-2</a>　·　<a href="https://arxiv.org/abs/2109.06761">HTOF</a>　·　<a href="https://arxiv.org/abs/2612.30798">OpenOrbit</a>　·　<a href="https://www.sdss4.org/dr17/irspec/use-radial-velocities/">SDSS-IV / APOGEE</a>　·　<a href="https://lamost.org/dr12/v2.0/catalogue">LAMOST DR12</a>　·　<a href="https://exoplanetarchive.ipac.caltech.edu/">NASA Exoplanet Archive</a>　·　<a href="https://doi.org/10.3847/1538-3881/ab04a8">Brandt 等（2019）</a>　·　<a href="https://access.archive-ouverte.unige.ch/access/metadata/45ab44a3-cf3a-4f49-92a4-a5c0b579dece/download#page=87">HD 205891 成像记录</a>。其余方法、致谢和版本说明见各子目录 README。以下五页保留上轮分析的原文与页码。</p>""")
doc='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>Gaia DR4 加速度源联合轨道分析</title><style>'+css+'</style><body>'+''.join(pages)+'</body></html>'
Path('analysis.html').write_text(doc)
r=HTML(string=doc,base_url=str(Path.cwd())).render()
print('pages',len(r.pages),flush=True)
for k,v in enumerate(r.pages):
 boxes=[b for b in v._page_box.descendants() if getattr(b,'element_tag',None)=='section']
 if not boxes:continue
 box=boxes[0];print(k+1,round(max(b.position_y+b.margin_height() for b in box.children if b.element_tag!='footer')),round(next((b.position_y for b in box.children if b.element_tag=='footer'),0)),flush=True)
out=fitz.open(stream=r.write_pdf(),filetype='pdf')
old=Path('previous_report.pdf')
if not old.exists():old=Path('upload/Gaia_DR4_Acceleration_CN.pdf')
with fitz.open(old) as a:out.insert_pdf(a)
out.set_toc([[1,t,i+1] for i,t in enumerate(['结果总览','观测与标定','完整解的筛选','重采样与外部核查','两个拟合实例','冷巨行星和褐矮星','污染与灵敏度','高精度 RV 复核','索引与复现','附录 · 前期全天交叉匹配'])])
out.set_metadata({'title':'Gaia DR4 加速度源 | Hipparcos、逐历元天测和 RV 联合轨道','subject':'2026-12-23 观测分析与逐源复核'})
out.save('Gaia_DR4_Acceleration_CN.pdf',garbage=4,deflate=True)
