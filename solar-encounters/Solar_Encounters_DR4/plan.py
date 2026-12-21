import numpy as np
from weasyprint import HTML
from pathlib import Path
h='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>太阳近遇恒星的行星与质心轨迹</title><style>
@page{size:A4;margin:19mm 17mm 17mm;@top-left{content:"SOLAR ENCOUNTERS /     GAIA DR4                                    研究组工作报告";font:9pt "Noto Sans CJK SC";color:#146c76}@bottom-left{content:"2026.12.18    •    RV   /   HIPPARCOS   /   GAIA DR4";font:8pt sans-serif;color:#47627a}@bottom-right{content:counter(page)"   /   "counter(pages);font:9pt sans-serif;color:#146c76}}
body{margin:0;font:10.4pt/1.56 "Noto Sans CJK SC";color:#20364a}section{break-before:page;border-top:2pt solid #136773;padding-top:4mm}
h1,h2,h3,p{margin:0 0 3mm}h1{font: bold 22pt/1.32 "Noto Sans CJK SC";color:#113951}h2{font-size:14pt;color:#08696a;margin:4mm 0 1.8mm}h3{color:#aa4f26;font-size:10pt;letter-spacing:.6pt}table{border-collapse:collapse;width:100%;font-size:9.6pt;margin:2mm 0 3mm}td,th{padding:1.6mm 2mm;text-align:right;border-bottom:.45pt solid #d3e2e4}th{background:#173f55;color:white;font-weight:500}td:first-child,th:first-child{text-align:left}tr:nth-child(odd){background:#f0f6f6}aside{padding:3mm 4mm;background:#e7f4f1;border-left:3pt solid #13877e;margin:3mm 0 4mm}small{display:block;font-size:9pt;line-height:1.55;color:#496276;margin:2mm 0}b,a{color:#096565}img{width:100%}a{text-decoration:underline}strong{color:#a44825}section:nth-of-type(2) td,section:nth-of-type(2) th{padding:1mm 2mm}section:nth-of-type(2) p{font-size:10.2pt}</style>'''
def page(n,title):
 global h
 h+=('<section>' if n==1 else '</section><section>')+f'<h3>0{n}　 /　'+['扩展课题','逐历元天测','信号复查','实施计划','近遇恒星样本'][n-1]+'</h3><h1>'+title+'</h1>'
def tab(data):
 global h
 h+='<table>'
 for j,row in enumerate(data.split(';')):
  tag='td' if j else 'th'
  h+='<tr>'+''.join(f'<{tag}>{v}</{tag}>' for v in row.split('|'))+'</tr>'
 h+='</table>'
page(1,'太阳近遇恒星的行星与质心轨迹')
h+='''<p>以 GJ 710 为起点，研究过去和未来掠过太阳附近的恒星，检验隐藏伴星如何影响近遇距离。主样本取最近距离小于 1 pc，另设 1–5 pc 的已知行星与候选系统作为方法检验样本。</p>
<aside><b>比邻星是关键补充。</b> NASA 系外行星档案收录了比邻星 b 和 d，但所用综合参数表缺少该星的径向速度。用 Gaia DR4 补齐后，直线运动估算它将在约 2.65 万年后距太阳 0.979 pc。已知行星来自既有发现，本次用 DR4 核查宿主的近遇轨迹。</aside>
<h2>三条互补的筛选路径</h2>'''
tab('起点|可计算样本|小于 1 pc|小于 5 pc;Taylor（2026）A/B 级近遇星|27 颗中已核查 8 颗|8 颗（文献）|不用于外推;NASA 已知行星宿主 × DR4|4,047 个源|1|33;DR4 行星候选表 × DR4 主表|7,166 个源|0|12')
h+='''<p>后两行按 DR4 源号去重，有 5 个源重叠，合计 <b>40 个源</b>。其中 39 个处在 1–5 pc。该集合混合已知行星和候选，不能直接计算行星发生率。近遇星的天测复查见第 2 页。</p>
<h2>可用作检验的已知系统</h2>'''
tab('宿主|估算最近距离|相对现在的时间|用途;比邻星|0.979 pc|未来 2.65 万年|检验径向速度零点;Ross 128|1.959 pc|未来 7.14 万年|低质量宿主;HD 40307|2.007 pc|过去 39.71 万年|多行星模型;HD 221420|2.780 pc|过去 113.82 万年|大质量伴星;ε Indi A|3.264 pc|未来 1.74 万年|已知宽轨巨行星')
h+='''<small>以距离 d、切向速度 vₜ 和径向速度 vᵣ 作直线初筛，最近距离为 d × vₜ / √(vₜ² + vᵣ²)。表中未积分银河系势。对比邻星，改用文献绝对径向速度 −22.204 km/s 代替 DR4 的 −20.895 km/s，得到 0.952 pc 和未来 2.67 万年。应在正式分析中加入南门二 AB 的引力及系统质心运动。[1–4]</small>
<p>历史对照另选 Scholz 星。这个红矮星与褐矮星系统约 8.05 万年前经过太阳附近，最近距离约 0.333 pc，适合检验双星质心订正。[5]</p>'''
page(2,'8 颗近遇恒星的 Gaia DR4 天测初筛')
h+='''<p>Taylor（2026）报告 27 颗 A/B 级近遇星。完整附表的 Zenodo 下载返回 403，本次使用论文表 1 和正文明确给出源号的 8 颗。已取得全部 8 颗的逐历元天测，剩余 19 颗尚未核查。</p>'''
tab('DR4 源号或名称|最近 pc|时间 Myr|过境数|RMS μas|峰值 天|单星 FAP;GJ 710|0.053|+1.28|67|31.0|88|30.51%;5571232118090082816|0.21|−1.16|88|46.3|93|17.96%;6608946489396474752|0.38|−2.73|62|31.1|125|75.04%;HD 32816|0.42|−5.15|54|59.0|3,200|62.63%;1132123559268892288|0.52|+2.59|84|40.9|621|1.84%;3619192060701871872|0.72|+1.44|43|77.5|353|28.77%;3429163740953448704|0.88|−12.2|62|35.8|1,665|0.82%;942146263731459456|0.90|−3.10|27|183.5|63|6.40%')
h+='''<small>距离和时间采用 Taylor 的银河系轨道积分结果，正号表示未来。RMS 为去除五参数天测模型后的沿扫描残差。峰值只表示网格内最高点，落在边界时尤其不能当成轨道周期。</small>
<h2>哪些信号值得跟进？</h2>
<p><b>第一优先：1132123559268892288。</b> 约 621 天的峰覆盖约 3 个周期。加入二维加速度后峰位保持在 608 天附近。建议先做邻星共同误差校正，再决定是否投入高精度光谱观测。</p>
<p><b>第二优先：3429163740953448704。</b> 约 1,665 天的峰接近 1,689 天的数据跨度，可能来自长期弯曲。其近遇时间约在 1,220 万年前，必须评估银河系势模型对样本归属的影响。</p>
<p><b>基准目标：GJ 710。</b> 继续执行 123 天与约 201 天信号的 RV 判别。以 0.595 倍太阳质量为假设，既有注入实验在 5.2 au、1 倍木星质量、偏心率 0.05 时检出率为 99.35%，只适用于该星的采样与噪声条件。</p>
<aside>单星 FAP 已考虑对周期的搜索。按 8 颗星作 Bonferroni 校正，最低值为 6.56%，仍高于 5%。目前不宜将任何一个峰列为行星发现。</aside>'''
page(3,'如何判断峰值来自轨道还是系统误差？')
h+='''<p>以 AGIS 采用的沿扫描 CCD 测量作逆方差过境平均。各过境等权，拟合两维位置、自行及视差，再对 60–3,200 天的 360 个对数周期逐一加入四个投影正弦系数。检验量为残差平方和的减少量。</p><img src="scan.png">
<small>图 1　横轴为试探周期，纵轴为轨道项拟合掉的基线残差功率比例。绿色采用五参数基线，橙色另加两个加速度项。两条曲线分母不同，重点看峰的位置是否稳定。</small>'''
tab('检查项|1132123559268892288|3429163740953448704;G 星等 / 视差|13.66 / 4.803 mas|13.05 / 1.938 mas;五参数基线的最强峰|621 天|1,665 天;固定峰位的拟合角半长轴|36 μas|48 μas;逐组删去数据后的范围|33–40 μas|41–53 μas;加速度基线的最强峰|608 天|91 天;加速度基线的单星 FAP|1.10%|4.42%')
h+='''<p>按相邻时间间隔超过一天分组，各组残差随机整体换号 5,000 次，每次重搜整个周期网格。改用归一化统计量后，两颗星的五参数单星 FAP 约为 2.56% 和 1.56%。随机换号假设不同组间独立，扫描规律引起的长期相关性可能导致显著性被高估。</p>
<h2>下一轮验证的判据</h2>
<p>在相似星等、颜色、扫描角和观测时刻的邻星中寻找共同残差。用留出的过境检验相位预测，并比较含加速度、轨道和扫描角谐波的模型。只有校正后峰仍稳定且注入检验表明方法保留真实信号时，再申请专门的 RV 验证。</p>
<small>角半长轴是从自由拟合的投影系数得到的表观尺度，存在选峰偏差。尚未验证主星质量、光心污染和暗伴星假设，不能据此给出行星质量。</small>'''
page(4,'从目标筛选到近遇轨迹的研究计划')
h+='''<h2>主结果应回答什么问题？</h2>
<p>对每颗恒星比较单星解与含伴星的质心解，分别报告最近距离、近遇时间、相对速度以及进入 0.1、0.5 和 1 pc 的概率。优先检验隐藏伴星是否会改变近遇分类，或显著增大近遇距离的不确定度。</p>'''
tab('建议进度|主要任务|可验收成果;第 1–2 周|补齐 27 星，核对源号与质心 RV|带出处、误差及缺测标记的目标表;第 3–4 周|复查两颗峰值星和 GJ 710|邻星校正、留组检验、噪声模型对比;第 5–7 周|联合 RV、天测和可用成像数据|单星与轨道模型证据、注入恢复图;第 8–10 周|银河系轨道积分与模型敏感性测试|近遇后验、阈值跨越概率及排名')
h+='''<h2>避免把样本选择误当成物理差异</h2>
<p>NASA 综合表中 4,877 个宿主名称，有 4,414 个通过 DR3 与 DR4 同号及位置初筛。要求正视差、自行与 RV 后剩 4,048 个名称，对应 4,047 个源。位置容差取 5 角秒与 30 年自行位移中的较大者。高速星须把坐标传播到同一历元并重新验证，换号源须查跨版本对应关系。</p>
<p>若研究发生率，先从完整恒星母样本建立与近遇距离无关的对照组，匹配恒星质量、距离、金属丰度、速度、双星状态和观测覆盖。对每颗星拟合检出效率，并模拟轨道运动对近遇筛选的影响。已知行星列表只用于检验流程。</p>
<aside><b>论文方向</b>　优先完成 GJ 710 和高杠杆目标的质心轨迹订正与冷巨行星限制。只有在补齐样本并验证选择函数后，再讨论近遇恒星的行星发生率。万至十万 au 量级的近遇距离本身不足以证明内行星轨道受到扰动。</aside>
<h2>数据与参考文献</h2>
<small>[1] <a href="https://doi.org/10.3847/2515-5172/aeccdb">Taylor 2026，Gaia DR4 太阳近遇星</a>　·　<a href="https://doi.org/10.5281/zenodo.24853229">目录与代码</a><br>
[2] <a href="https://exoplanetarchive.ipac.caltech.edu/docs/TAP/usingTAP.html">NASA Exoplanet Archive，PSCompPars</a>　·　[3] <a href="https://gea.esac.esa.int/archive/">ESA Gaia Archive，DR4 / DPAC</a><br>
[4] <a href="https://doi.org/10.3847/1538-3881/abfaff">Akeson 等，2021，南门二系统天测及比邻星绝对速度</a><br>
[5] <a href="https://doi.org/10.1088/2041-8205/800/1/L17">Mamajek 等，2015</a>　·　<a href="https://arxiv.org/abs/1908.06994">Dupuy 等，2019，Scholz 星的质量与历史近遇</a><br>
组内基础：GJ710_DR4_CN.pdf 及配套计算文件。检索与分析日期为 2026 年 12 月 18 日。</small>'''.replace('高杠杆目标','重点目标')
HTML(string=h+'</section></html>',base_url='.').write_pdf('../Solar_Encounters_DR4_CN.pdf')
