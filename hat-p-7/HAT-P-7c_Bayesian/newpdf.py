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
s+="""<section><h1>HAT-P-7c 的联合贝叶斯轨道分析</h1>
<aside><b>补充 RV 后，质量分布的低端上移，倾角仍然难以确定。</b> 在基准先验和暗伴星假设下，质量后验中位数为 0.273 倍太阳质量。低质量恒星更受支持，但褐矮星轨道仍能很好地拟合观测。</aside>
<h2>同一模型下比较新旧数据</h2>"""
table('数据组合|真实质量（木星质量）|倾角|质量低于 80 的概率/原始 117 个 RV|260 [129, 465]|88° [53°, 127°]|2.6%/另加 2014–2016 年 9 点|272 [135, 487]|85° [52°, 125°]|2.9%/再加 2018–2022 年 4 点|286 [161, 478]|93° [55°, 128°]|1.5%')
s+="""<small>每行都使用 677 个凌星时刻和 700 个 Gaia DR4 沿扫描测量。括号内为等尾 68% 可信区间。80 倍木星质量只是比较用的阈值。各行分别采样，小概率差异有数值不确定性。</small>
<img src="posterior.png"><figcaption>图 1　分别归一化的质量与倾角后验密度。橙色区域为质量小于 80 倍木星质量的区间。倾角在 90° 两侧均有大量后验权重。倾角是外轨道相对于视线的倾角，不能直接给出内外轨道互倾角。</figcaption>
<h2>更新后的轨道参数</h2>"""
table('参数|中位数|68% 可信区间|95% 可信区间/真实质量（木星质量）|286|161–478|91–696/视线倾角|93°|55°–128°|41°–140°/轨道周期（年）|97|49–213|31–512/相对轨道半长轴（au）|25.7|16.0–44.5|11.5–80.6/偏心率|0.62|0.45–0.81|0.30–0.92')
s+="""<p>上一版的 87.4 倍木星质量是旧数据下的最优点。用同一套贝叶斯方法重算旧数据，中位数已达 260 倍木星质量。新增观测使中位数增加约 26 倍木星质量，而高质量端依然很宽。</p></section>
<section><h1>新增观测的来源与结论边界</h1>
<p><a href="https://arxiv.org/abs/2505.07927">Yang、Su 与 Winn（2025），ApJ 986, 117</a> 的图 1a 给出 56 个 HIRES 速度。我从公开矢量图的误差棒恢复历元与速度。38 个重叠历元的速度差中位数为 −34.80 m/s，标准差为 1.59 m/s。只追加原 HIRES 序列结束后的 13 点，以下四点的日期也与 Keck 档案一致。</p>"""
table('观测日期（UT）|BJD − 2450000|图中 RV（m s⁻¹）|对齐后 RV（m s⁻¹）/2018-07-01|8300.921|365.1|399.89 ± 8.15/2018-09-29|8390.839|453.7|488.50 ± 8.73/2019-10-09|8765.893|499.2|534.02 ± 8.51/2022-06-10|9741.100|302.1|336.92 ± 8.33')
s+="""<small>这些速度仍含内行星信号。采用图中误差棒与 4 m/s 附加项的平方和开方，未传播共享零点误差。尚未获得原作者的电子表。另查到 KPF 曝光，未取得可验证的跨夜速度序列，未用于拟合。</small>
<h2>为什么仍不能排除褐矮星？</h2>
<p>把旧版轨道直接用于新数据，仅重拟合线性项，χ² 为 1411.41。固定质量、重新优化轨道后，50、87.4、150 和 300 倍木星质量对应的 χ² 分别为 1353.28、1354.02、1353.96 和 1354.76。少数低质量轨道的拟合质量很好，但积分后权重很小。后验概率取决于先验和允许的轨道参数空间。</p>"""
table('改变一项假设|质量中位数（木星质量）|68% 可信区间/去掉 2022 年最后一个 RV|261|142–474/改用图中全部凌星外 HIRES 速度|276|156–462/降低 Gaia 同次过境观测权重|256|138–451/计时模型加入二次星历项|325|186–513/将质量先验改为线性均匀|373|220–585/将质量先验上限降至 400 倍木星质量|236|143–337')
s+="""<h2>模型与复核重点</h2><p>周期和真实质量取对数均匀先验，范围分别为 8–1000 年和 2–800 倍木星质量。偏心率在 0–0.95 均匀，轨道方向各向同性。主星质量采用 1.51 ± 0.045 倍太阳质量。用 dynesty 做嵌套采样，再对线性轨道振幅作条件抽样和先验校正。三次独立基准运行的质量中位数为 277、281 和 300 倍木星质量。</p>
<small>采用线性星历加光行时延、圆形内轨道和固定仪器噪声。拟合中忽略了伴星光通量及动力学计时项。优先取得 HIRES 原表并复核 2022 年观测，再加入光心模型和新的同仪器 RV。<br>资料　<a href="https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html">ESA/Gaia/DPAC · DR4 2129256395211984000</a>　|　<a href="https://arxiv.org/abs/1407.7516">Lund 等（2014）</a>　|　<a href="https://koa.ipac.caltech.edu/">Keck Observatory Archive</a></small></section>"""
HTML(string=s,base_url='.').write_pdf('HAT-P-7c_Bayesian_CN.pdf')
