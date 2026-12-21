from weasyprint import HTML
s="""<!doctype html><html lang="zh-CN"><meta charset=utf-8><title>HAT-P-7c 的质量与轨道倾角 | Gaia DR4 联合分析</title><style>
@page{size:A4;margin:21mm 18mm 19mm;@top-left{content:"GAIA DR4    /    HAT-P-7     •     ORBIT ANALYSIS";font: bold 9pt sans-serif;color:#137675}@top-right{content:"2026.12.18";font:9pt sans-serif;color:#45596c}@bottom-left{content:"HAT-P-7c    /    初步研究报告";font:9pt 'Noto Sans CJK SC';color:#476379}@bottom-right{content:counter(page)"   /   2";font:9pt sans-serif;color:#476379}}
body{font:10.4pt/1.62 'Noto Sans CJK SC';color:#19364b;margin:0}section+section{break-before:page}h1{border-top:2px solid #117c79;font-size:21pt;padding-top:10px;margin:0 0 10px;line-height:1.4}h2{font-size:13pt;margin:15px 0 5px;color:#006e70}p{margin:5px 0 8px}aside{background:#e8f4f2;border-left:4px solid #117c79;padding:10px 13px;margin:9px 0}table{border-collapse:collapse;width:100%;font-size:9.5pt;margin:7px 0}td,th{padding:4px 7px;text-align:right;border-bottom:1px solid #d6e1e5}td:first-child,th:first-child{text-align:left}th{color:white;background:#204560}tr:nth-child(odd){background:#f1f6f8}small,figcaption{display:block;color:#476379;font-size:9pt;line-height:1.55}img{width:100%;display:block}a{color:#006a78}pre{font:9pt/1.45 monospace;background:#eef3f5;padding:10px}b{color:#006e70}</style>"""
def table(rows):
 global s
 s+='<table>'
 for i,r in enumerate(rows.split('/')):
  tag='td' if i else 'th'
  s+='<tr>'+''.join('<'+tag+'>'+x+'</'+tag+'>' for x in r.split('|'))+'</tr>'
 s+='</table>'
s+="""<section><h1>HAT-P-7c｜KPF 光谱与联合轨道更新</h1>
<aside><b>新增三晚相对速度未能显著缩小质量或倾角区间。</b> 绿臂试算的质量后验中位数约为 0.30 倍太阳质量。2023 年相对速度在红、绿臂相差约 156 m/s，故以下结果用于评估新增数据的价值，不能作为已完成跨年定标的精密 RV。</aside>
<h2>14 次曝光只提供两个独立的跨夜速度差</h2>"""
table('日期（UT）|曝光数|绿臂 RV¹|红臂 RV¹|试算噪声¹/2023-07-11|1|−125|−281|100/2025-03-06|1|0|0|40/2025-07-10|12|+7|−21|50')
s+="""<small>¹ 单位均为 m/s。以 2025 年 3 月为参考，速度含内行星 b 的信号。参考夜也有测量误差。模型拟合独立的 KPF 常数零点，等价于考虑两个差值共享参考夜。表中噪声是人为设置的敏感性测试值。</small>
<img src="KPF_orders.png"><figcaption>图 1　代表性提取方案下各谱阶相对于 3 月的速度与臂内中位数。采用 1.5 像素平滑及平场残差校正。表中数值对四种方案的中位数再取中位数。红臂散布较大，作为独立替换测试。</figcaption>
<h2>光谱提取与质量检查</h2>
<p>从 Keck 档案取得 14 个原始科学帧、6 个激光频率梳帧、6 个平场帧和 3 月的一级定标光谱。7 月的 12 帧来自仪器测试，同夜合并。将三条科学光纤的信号合并，按频率梳测得的谱阶和像素漂移重采样，以 3 月一级光谱为模板互相关，校正地球质心运动后逐阶相减。</p>
<p>绿臂 22 阶的四种提取方案给出 −142 至 −117 m/s，红臂 16 阶给出 −304 至 −256 m/s。对提取后的绿臂光谱施加 ±200 m/s 数值位移，恢复的中位数偏差小于 0.4 m/s。此检查只验证位移算法，无法检验原始图像、波长解或跨夜零点。</p>
<small>来源　<a href="https://koa.ipac.caltech.edu/">Keck Observatory Archive</a>　·　Y086 / Laughlin，U261 / Dressing，E498 / Walawender。3 月一级光谱使用 KPF DRP v2.8.2。原始文件索引与下载地址见 manifest.csv。</small></section>
<section><h1>联合后验与稳健性检验</h1>
<p>在原有 130 个 RV、677 个凌星中心时刻和 700 个 Gaia DR4 沿扫描测量上加入三个 KPF 夜平均值。采用同一条外轨道描述主星天球运动、视向速度与光行时延，保留内行星圆轨道振幅和五台仪器各自的速度零点。</p>"""
table('参数|原后验中位数 [68%]|加入绿臂 [68%]|加入绿臂 95%/质量（木星质量）|286 [161, 478]|312 [181, 509]|106–705/倾角（度）|93 [55, 128]|94 [55, 127]|41–140/周期（年）|97 [49, 213]|107 [56, 225]|35–535/半长轴（au）|25.7 [16.0, 44.5]|27.6 [17.5, 46.4]|12.5–83.8/偏心率|0.62 [0.45, 0.81]|0.61 [0.44, 0.79]|0.30–0.92')
s+="""<aside>质量的 68% 区间宽度由约 317 增至 328 倍木星质量，倾角的 95% 区间几乎不变。绿臂试算中，质量低于 80 倍木星质量的权重约为 0.6%，倾角大于 90° 的权重约为 53%。两项均依赖模型，不能据此确定轨道方向或排除褐矮星。</aside>
<h2>更换速度或误差后，结果变化多大？</h2>"""
table('测试|质量中位数（木星质量）|68% 可信区间/绿臂三次运行合并|312|181–509/用红臂替代绿臂|323|189–513/绿臂误差加倍|304|178–496/绿臂误差减半|312|176–512/移除 2023 年历元|294|157–483/绿臂原始光谱两两互相关¹|310|182–486')
s+="""<small>¹ 采用相对 3 月的两个差值。三组两两互相关未完全闭合，绿臂一组方案的闭合差约 103 m/s。此项只用于诊断，没有加入第三个重复差值。</small>
<p>三次绿臂嵌套采样分别得到 297、313、325 倍木星质量。对原后验按 KPF 似然重新加权，固定内行星半振幅为 214 m/s，得到 292 [168, 486]。两种估计的差异提示采样与模型不确定性足以影响较小的中位数变化。</p>
<h2>下一步最需要核实的量</h2>
<p>用逐光纤提取、逐夜波长解和同夜稳定星复核跨年零点。用一致管线重算 2023 和 2025 年速度后，再检验红绿臂差异和三夜闭合差。当前沿用暗伴星假设，质量与周期分别在 2–800 倍木星质量和 8–1000 年内取对数均匀先验。下一轮应加入伴星光通量和仪器相关噪声。</p>
<small>历史输入　<a href="https://arxiv.org/abs/2505.07927">Yang 等（2025）图 1a 数字化补充速度</a>　·　ESA/Gaia/DPAC DR4 2129256395211984000　·　课题组 RV 与计时数据。详细先验与再现步骤见数据包。</small></section>"""
HTML(string=s,base_url='.').write_pdf('HAT-P-7c_KPF_CN.pdf')
