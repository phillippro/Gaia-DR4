# Run from the physical subdirectory. The first-round RVS graphic is frozen from the 34-source analysis.
import os
from pathlib import Path
ROOT=Path(os.environ.get('GJCC_REFIT', Path(__file__).resolve().parent.parent))
from weasyprint import HTML
from pathlib import Path
import csv
data=list(csv.DictReader((ROOT/'targets.csv').open()))
def frame(i,k,title,body):
 return f'<section><header>AI4Gaia　/　GAIA DR4 <b>{k}</b></header><h1>{title}</h1>'+body+f'<footer><b>GJCC　·　逐历元天测与光谱联合复核</b><span>2026 年 12 月 23 日　　 {i} / 11</span></footer></section>'
src="""<html lang="zh"><head><meta charset="utf-8"><title>AI4Gaia｜长周期伴星候选体的联合轨道与质量约束</title><style>
@page{size:A4;margin:0}*{box-sizing:border-box}body{margin:0;color:#233E53;background:white;font:10.4pt/1.64 'Noto Sans CJK SC',sans-serif}
section{padding:13mm 15mm 14mm;width:210mm;height:297mm;position:relative;break-after:page}
section:last-child{break-after:auto}header, footer{font: bold 9.3pt 'Noto Sans CJK SC';color:#0a776b;border-bottom:1.3pt solid #078070;padding-bottom:3mm}
header b,footer span{float:right;color:#536b7c;font-weight:normal}footer{position:absolute;left:15mm;right:15mm;bottom:10.5mm;border:none;border-top:0.6pt solid #BCCFD8;padding:3mm 0 0;font-size:8.6pt}
h1{font-size:20.3pt;margin:5mm 0 3mm;color:#0b2a42;line-height:1.32}p{margin:2mm 0 3mm}h2{color:#12344F;font-size:13.1pt;margin:4.6mm 0 1.8mm;line-height:1.4}
.intro{font-size:11.25pt;line-height:1.65}aside{border-left:3px solid #00776C;padding:3.2mm 4mm;margin:3.6mm 0;background:#e6f5f1}
aside.warn{background:#FDF1E3;border-color:#B85014}strong,b{font-weight:700}small,.small{font-size:9.1pt;line-height:1.55;color:#476377}table{border-collapse:collapse;width:100%;font-size:9.45pt;margin:2mm 0 2.5mm}
td,th{padding:1.7mm 2mm;text-align:left;border-bottom:.5pt solid #ccdade}th{background:#103047;color:white;font-size:8.9pt}
tr:nth-child(odd){background:#f1f6f8}td:first-child{color:#007769;font-weight:700}tr.v td{background:#e2f4ee;color:#03574f;font-weight:700}
.many td,.many th{padding:1.35mm 1.1mm;font-size:8.85pt;text-align:right;font-family:'Lato','Noto Sans CJK SC';white-space:nowrap}
.many td:nth-child(2),.many th:nth-child(2),.many td:last-child,.many th:last-child{text-align:left}.many td:last-child{font-size:8.3pt}a{color:#196598;text-decoration:none} .num{font-family:'Lato',sans-serif}
.sub{color:#08766d;font-size:9.4pt;font-weight:700}.trim td,.trim th{padding:1.35mm 1.55mm;font-size:9.1pt}.trim td{font-variant-numeric:tabular-nums}.teal{color:#007769}.r{color:#b45521}.detail{font-size:10.1pt;line-height:1.63}.detail h2{margin-top:4mm}svg{display:block}.ct{font-size:12pt;background:#EFF5F8;text-align:center;padding:3mm;margin:3mm 0;color:#12344F}
</style></head><body>"""
src+=frame(1,'联合拟合　/　更新结论','两颗长周期候选体的质量能测到多准？',"""
<p class="intro"><strong>12 号更像有一颗低质量恒星伴星。</strong>只有一颗暗伴星时，质量中位数为 0.43 个太阳质量。17 号的高质量尾部更依赖光度与演化假设。两颗星都需要补测以确定周期。</p>
<aside><strong>原来的 3,343.78 天峰来自搜索边界。</strong>旧算法把 2,758.62 天的起始周期加倍，再把搜索频率限制在新起点的 1.65 倍以内。34 次拟合都停在同一下限。取消限制后，没有一颗星在原周期 ±5% 内的后验权重超过 12%。</aside>
<h2>联合拟合结果　·　单颗暗伴星假设</h2>
<table><tr><th>Gaia DR4 source_id</th><th>天测 / RV</th><th>周期中位数及 68% 区间</th><th>伴星质量（太阳质量）</th></tr>
<tr><td>3675257498632709248</td><td>60 / 39</td><td>@12P@</td><td>@12M@</td></tr>
<tr><td>1956818887114347904</td><td>163 / 66</td><td>@17P@</td><td>@17M@</td></tr></table>
<p class="small">中位数及第 16 至 84 百分位。天测与 RV 共用三维轨道，质量已计入倾角。第 2–4 页保留原 34 源筛查，第 5–11 页给出两颗星的物理拟合。两轮使用的模型、先验与周期范围不同。</p>
<svg xmlns="http://www.w3.org/2000/svg" width="100%" viewBox="0 0 670 144" style="display:block;margin:0 0 1mm"><text x="2" y="12" font-weight="bold" fill="#163850" font-size="12">3675257498632709248</text><path d="M32,98.78947368421052h291" stroke="#cedde5" stroke-width="0.8"/><text fill="#546778" font-size="10.6" x="27" y="102.78947368421052" text-anchor="end">-4</text><path d="M32,60.89473684210526h291" stroke="#cedde5" stroke-width="0.8"/><text fill="#546778" font-size="10.6" x="27" y="64.89473684210526" text-anchor="end">0</text><path d="M32,23.0h291" stroke="#cedde5" stroke-width="0.8"/><text fill="#546778" font-size="10.6" x="27" y="27.0" text-anchor="end">4</text><text fill="#546778" font-size="11" x="82" y="134" text-anchor="middle">2015</text><text fill="#546778" font-size="11" x="180" y="134" text-anchor="middle">2017</text><text fill="#546778" font-size="11" x="278" y="134" text-anchor="middle">2019</text><path d="M64.19778075827458,85.87118442105263V110.59635578947368" stroke="#6a9ea0" stroke-width=".9"/><circle cx="64.19778075827458" cy="98.23377010526316" r="2.35" fill="#00776c"/><path d="M64.22141141708289,75.15733242105263V93.56719431578948" stroke="#6a9ea0" stroke-width=".9"/><circle cx="64.22141141708289" cy="84.36226336842105" r="2.35" fill="#00776c"/><path d="M112.71175076634745,78.68615284210526V91.38843452631579" stroke="#6a9ea0" stroke-width=".9"/><circle cx="112.71175076634745" cy="85.03729368421052" r="2.35" fill="#00776c"/><path d="M125.46581149605231,79.22158842105264V89.88675515789473" stroke="#6a9ea0" stroke-width=".9"/><circle cx="125.46581149605231" cy="84.55417178947368" r="2.35" fill="#00776c"/><path d="M125.47574059511157,75.20683810526316V90.74297157894736" stroke="#6a9ea0" stroke-width=".9"/><circle cx="125.47574059511157" cy="82.97490484210526" r="2.35" fill="#00776c"/><path d="M125.49937460733167,84.46256978947369V96.10955505263158" stroke="#6a9ea0" stroke-width=".9"/><circle cx="125.49937460733167" cy="90.28606242105263" r="2.35" fill="#00776c"/><path d="M126.03636589118787,76.6574426631579V87.39556870526316" stroke="#6a9ea0" stroke-width=".9"/><circle cx="126.03636589118787" cy="82.02650568421052" r="2.35" fill="#00776c"/><path d="M126.06992893369193,78.02148768421053V87.78364747368421" stroke="#6a9ea0" stroke-width=".9"/><circle cx="126.06992893369193" cy="82.90256757894737" r="2.35" fill="#00776c"/><path d="M126.07985796671665,82.457402V92.94190747368421" stroke="#6a9ea0" stroke-width=".9"/><circle cx="126.07985796671665" cy="87.6996547368421" r="2.35" fill="#00776c"/><path d="M131.33230366502994,80.57230794736842V97.62117373684211" stroke="#6a9ea0" stroke-width=".9"/><circle cx="131.33230366502994" cy="89.09674084210526" r="2.35" fill="#00776c"/><path d="M136.36018186885167,74.33052421052632V83.56137894736842" stroke="#6a9ea0" stroke-width=".9"/><circle cx="136.36018186885167" cy="78.94595157894736" r="2.35" fill="#00776c"/><path d="M136.3701109362919,78.97497989473683V88.80385905263158" stroke="#6a9ea0" stroke-width=".9"/><circle cx="136.3701109362919" cy="83.88941947368421" r="2.35" fill="#00776c"/><path d="M137.3669982132817,73.00968894736842V82.5065154736842" stroke="#6a9ea0" stroke-width=".9"/><circle cx="137.3669982132817" cy="77.75810221052632" r="2.35" fill="#00776c"/><path d="M137.37692747844676,73.84026635789473V82.98056101052632" stroke="#6a9ea0" stroke-width=".9"/><circle cx="137.37692747844676" cy="78.41041368421052" r="2.35" fill="#00776c"/><path d="M149.7604883361878,68.71249456842105V78.76501974736843" stroke="#6a9ea0" stroke-width=".9"/><circle cx="149.7604883361878" cy="73.73875715789474" r="2.35" fill="#00776c"/><path d="M151.30389236980272,70.82034923157894V82.25371182105263" stroke="#6a9ea0" stroke-width=".9"/><circle cx="151.30389236980272" cy="76.53703052631579" r="2.35" fill="#00776c"/><path d="M151.32751923806995,66.01600494736843V78.83417821052632" stroke="#6a9ea0" stroke-width=".9"/><circle cx="151.32751923806995" cy="72.42509157894737" r="2.35" fill="#00776c"/><path d="M175.21913259579537,60.993873263157894V74.14107326315789" stroke="#6a9ea0" stroke-width=".9"/><circle cx="175.21913259579537" cy="67.5674732631579" r="2.35" fill="#00776c"/><path d="M181.69040446914755,67.66530136842104V77.43561989473685" stroke="#6a9ea0" stroke-width=".9"/><circle cx="181.69040446914755" cy="72.55046063157894" r="2.35" fill="#00776c"/><path d="M199.80382048286697,60.45089331578947V72.21176552631579" stroke="#6a9ea0" stroke-width=".9"/><circle cx="199.80382048286697" cy="66.33132942105263" r="2.35" fill="#00776c"/><path d="M202.5304946427791,65.71556221052631V76.02774515789474" stroke="#6a9ea0" stroke-width=".9"/><circle cx="202.5304946427791" cy="70.87165368421053" r="2.35" fill="#00776c"/><path d="M206.82098233206216,58.856164368421055V68.93730310526317" stroke="#6a9ea0" stroke-width=".9"/><circle cx="206.82098233206216" cy="63.8967337368421" r="2.35" fill="#00776c"/><path d="M225.373312343007,68.40356615789474V82.39057700000001" stroke="#6a9ea0" stroke-width=".9"/><circle cx="225.373312343007" cy="75.39707157894736" r="2.35" fill="#00776c"/><path d="M232.03631963599832,45.28313761052631V64.32977129473684" stroke="#6a9ea0" stroke-width=".9"/><circle cx="232.03631963599832" cy="54.806454452631584" r="2.35" fill="#00776c"/><path d="M250.09441716267406,58.1016193368421V67.47532017894737" stroke="#6a9ea0" stroke-width=".9"/><circle cx="250.09441716267406" cy="62.78846975789474" r="2.35" fill="#00776c"/><path d="M257.2260173627358,57.06898766315789V68.75320734736843" stroke="#6a9ea0" stroke-width=".9"/><circle cx="257.2260173627358" cy="62.91109750526316" r="2.35" fill="#00776c"/><path d="M279.20828973986977,41.71007442105264V55.13429821052632" stroke="#6a9ea0" stroke-width=".9"/><circle cx="279.20828973986977" cy="48.422186315789475" r="2.35" fill="#00776c"/><path d="M282.32722199772456,55.85317401578947V64.61908022631579" stroke="#6a9ea0" stroke-width=".9"/><circle cx="282.32722199772456" cy="60.23612712105263" r="2.35" fill="#00776c"/><path d="M325.24827540056003,46.0070372631579V58.07664736842106" stroke="#6a9ea0" stroke-width=".9"/><circle cx="325.24827540056003" cy="52.041842315789474" r="2.35" fill="#00776c"/><path d="M329.15625320870413,48.94936150526317V68.63911055789474" stroke="#6a9ea0" stroke-width=".9"/><circle cx="329.15625320870413" cy="58.794236031578954" r="2.35" fill="#00776c"/><text x="340" y="12" font-weight="bold" fill="#163850" font-size="12">1956818887114347904</text><path d="M370,113.0h291" stroke="#cedde5" stroke-width="0.8"/><text fill="#546778" font-size="10.6" x="365" y="117.0" text-anchor="end">-35</text><path d="M370,83.0h291" stroke="#cedde5" stroke-width="0.8"/><text fill="#546778" font-size="10.6" x="365" y="87.0" text-anchor="end">-30</text><path d="M370,53.0h291" stroke="#cedde5" stroke-width="0.8"/><text fill="#546778" font-size="10.6" x="365" y="57.0" text-anchor="end">-25</text><path d="M370,23.0h291" stroke="#cedde5" stroke-width="0.8"/><text fill="#546778" font-size="10.6" x="365" y="27.0" text-anchor="end">-20</text><text fill="#546778" font-size="11" x="420" y="134" text-anchor="middle">2015</text><text fill="#546778" font-size="11" x="518" y="134" text-anchor="middle">2017</text><text fill="#546778" font-size="11" x="616" y="134" text-anchor="middle">2019</text><path d="M399.69458000140685,70.98025700000001V85.499927" stroke="#6a9ea0" stroke-width=".9"/><circle cx="399.69458000140685" cy="78.240092" r="2.35" fill="#00776c"/><path d="M399.71821363186996,77.04669560000002V98.88882440000002" stroke="#6a9ea0" stroke-width=".9"/><circle cx="399.71821363186996" cy="87.96776" r="2.35" fill="#00776c"/><path d="M399.728142507156,64.80222800000001V81.308648" stroke="#6a9ea0" stroke-width=".9"/><circle cx="399.728142507156" cy="73.05543800000001" r="2.35" fill="#00776c"/><path d="M399.75177613269466,55.5795752V77.47856479999999" stroke="#6a9ea0" stroke-width=".9"/><circle cx="399.75177613269466" cy="66.52906999999999" r="2.35" fill="#00776c"/><path d="M399.78533848771303,66.495422V94.05242599999998" stroke="#6a9ea0" stroke-width=".9"/><circle cx="399.78533848771303" cy="80.273924" r="2.35" fill="#00776c"/><path d="M415.0848442066724,74.5373354V93.98855660000001" stroke="#6a9ea0" stroke-width=".9"/><circle cx="415.0848442066724" cy="84.262946" r="2.35" fill="#00776c"/><path d="M427.0288388787151,82.73850019999999V100.04193980000001" stroke="#6a9ea0" stroke-width=".9"/><circle cx="427.0288388787151" cy="91.39022" r="2.35" fill="#00776c"/><path d="M434.76537990162524,78.19924280000001V91.8210932" stroke="#6a9ea0" stroke-width=".9"/><circle cx="434.76537990162524" cy="85.01016800000001" r="2.35" fill="#00776c"/><path d="M437.91864628566077,63.281232200000005V81.61059979999999" stroke="#6a9ea0" stroke-width=".9"/><circle cx="437.91864628566077" cy="72.445916" r="2.35" fill="#00776c"/><path d="M437.92857529631374,66.60449839999998V80.4484616" stroke="#6a9ea0" stroke-width=".9"/><circle cx="437.92857529631374" cy="73.52647999999999" r="2.35" fill="#00776c"/><path d="M456.32709622393554,74.3174558V86.29656020000002" stroke="#6a9ea0" stroke-width=".9"/><circle cx="456.32709622393554" cy="80.307008" r="2.35" fill="#00776c"/><path d="M456.9547858875767,56.853939800000006V72.1632362" stroke="#6a9ea0" stroke-width=".9"/><circle cx="456.9547858875767" cy="64.508588" r="2.35" fill="#00776c"/><path d="M465.8774923066783,72.61863199999999V85.97092400000002" stroke="#6a9ea0" stroke-width=".9"/><circle cx="465.8774923066783" cy="79.29477800000001" r="2.35" fill="#00776c"/><path d="M470.0237339982473,58.6828778V71.7992822" stroke="#6a9ea0" stroke-width=".9"/><circle cx="470.0237339982473" cy="65.24108" r="2.35" fill="#00776c"/><path d="M476.1352158138893,75.09778219999998V98.34480979999998" stroke="#6a9ea0" stroke-width=".9"/><circle cx="476.1352158138893" cy="86.721296" r="2.35" fill="#00776c"/><path d="M476.16877953589074,80.75351839999998V110.37862159999999" stroke="#6a9ea0" stroke-width=".9"/><circle cx="476.16877953589074" cy="95.56606999999998" r="2.35" fill="#00776c"/><path d="M477.50116517509264,52.9097702V85.3806698" stroke="#6a9ea0" stroke-width=".9"/><circle cx="477.50116517509264" cy="69.14522" r="2.35" fill="#00776c"/><path d="M477.5446455787844,48.8002802V70.61289979999998" stroke="#6a9ea0" stroke-width=".9"/><circle cx="477.5446455787844" cy="59.70658999999999" r="2.35" fill="#00776c"/><path d="M477.5782057139636,47.1795164V85.60079959999999" stroke="#6a9ea0" stroke-width=".9"/><circle cx="477.5782057139636" cy="66.390158" r="2.35" fill="#00776c"/><path d="M493.0708719888312,67.814852V79.354004" stroke="#6a9ea0" stroke-width=".9"/><circle cx="493.0708719888312" cy="73.584428" r="2.35" fill="#00776c"/><path d="M498.58952060299293,55.8822032V68.6853968" stroke="#6a9ea0" stroke-width=".9"/><circle cx="498.58952060299293" cy="62.2838" r="2.35" fill="#00776c"/><path d="M498.59944930717074,74.6951924V87.35759959999999" stroke="#6a9ea0" stroke-width=".9"/><circle cx="498.59944930717074" cy="81.026396" r="2.35" fill="#00776c"/><path d="M507.7138108683157,74.5051658V84.91999819999998" stroke="#6a9ea0" stroke-width=".9"/><circle cx="507.7138108683157" cy="79.712582" r="2.35" fill="#00776c"/><path d="M513.264382248243,51.51252799999998V66.30356" stroke="#6a9ea0" stroke-width=".9"/><circle cx="513.264382248243" cy="58.90804399999999" r="2.35" fill="#00776c"/><path d="M520.5058284741049,69.93621283999998V81.32613116" stroke="#6a9ea0" stroke-width=".9"/><circle cx="520.5058284741049" cy="75.63117199999999" r="2.35" fill="#00776c"/><path d="M527.9339259506539,55.334487800000005V70.1733122" stroke="#6a9ea0" stroke-width=".9"/><circle cx="527.9339259506539" cy="62.7539" r="2.35" fill="#00776c"/><path d="M527.9911190742337,74.9461124V92.22626360000001" stroke="#6a9ea0" stroke-width=".9"/><circle cx="527.9911190742337" cy="83.586188" r="2.35" fill="#00776c"/><path d="M528.0246835436944,44.49265940000002V64.65272060000001" stroke="#6a9ea0" stroke-width=".9"/><circle cx="528.0246835436944" cy="54.57269000000001" r="2.35" fill="#00776c"/><path d="M528.0582403217629,66.67262179999999V80.48356220000001" stroke="#6a9ea0" stroke-width=".9"/><circle cx="528.0582403217629" cy="73.578092" r="2.35" fill="#00776c"/><path d="M528.068168865205,76.02897140000002V96.2636366" stroke="#6a9ea0" stroke-width=".9"/><circle cx="528.068168865205" cy="86.14630400000001" r="2.35" fill="#00776c"/><path d="M528.0918008786184,65.39335100000001V77.895233" stroke="#6a9ea0" stroke-width=".9"/><circle cx="528.0918008786184" cy="71.64429200000001" r="2.35" fill="#00776c"/><path d="M528.12536537913,62.432750599999984V78.65005339999999" stroke="#6a9ea0" stroke-width=".9"/><circle cx="528.12536537913" cy="70.54140199999999" r="2.35" fill="#00776c"/><path d="M528.1924827760888,70.85669779999998V82.98801019999999" stroke="#6a9ea0" stroke-width=".9"/><circle cx="528.1924827760888" cy="76.92235399999998" r="2.35" fill="#00776c"/><path d="M528.202411166973,65.65203439999999V81.32262560000001" stroke="#6a9ea0" stroke-width=".9"/><circle cx="528.202411166973" cy="73.48733" r="2.35" fill="#00776c"/><path d="M528.2695324134438,67.06682V86.136692" stroke="#6a9ea0" stroke-width=".9"/><circle cx="528.2695324134438" cy="76.601756" r="2.35" fill="#00776c"/><path d="M528.293164766578,56.77010419999999V70.1920598" stroke="#6a9ea0" stroke-width=".9"/><circle cx="528.293164766578" cy="63.481081999999994" r="2.35" fill="#00776c"/><path d="M528.3030931994426,50.4678674V96.7777406" stroke="#6a9ea0" stroke-width=".9"/><circle cx="528.3030931994426" cy="73.622804" r="2.35" fill="#00776c"/><path d="M528.3267255606431,53.9066786V69.5341814" stroke="#6a9ea0" stroke-width=".9"/><circle cx="528.3267255606431" cy="61.72043" r="2.35" fill="#00776c"/><path d="M528.3366464587957,59.1037022V93.44434579999998" stroke="#6a9ea0" stroke-width=".9"/><circle cx="528.3366464587957" cy="76.274024" r="2.35" fill="#00776c"/><path d="M528.3702110476356,74.269934V95.26456999999999" stroke="#6a9ea0" stroke-width=".9"/><circle cx="528.3702110476356" cy="84.767252" r="2.35" fill="#00776c"/><path d="M528.4037833379173,54.54579260000001V79.2916874" stroke="#6a9ea0" stroke-width=".9"/><circle cx="528.4037833379173" cy="66.91874000000001" r="2.35" fill="#00776c"/><path d="M535.9054972815145,78.38019559999998V102.29712439999997" stroke="#6a9ea0" stroke-width=".9"/><circle cx="535.9054972815145" cy="90.33865999999999" r="2.35" fill="#00776c"/><path d="M558.5041498677415,68.7041204V79.8398396" stroke="#6a9ea0" stroke-width=".9"/><circle cx="558.5041498677415" cy="74.27198" r="2.35" fill="#00776c"/><path d="M567.5851249867762,55.46620820000001V66.70296379999999" stroke="#6a9ea0" stroke-width=".9"/><circle cx="567.5851249867762" cy="61.08458600000001" r="2.35" fill="#00776c"/><path d="M570.9956592342949,64.89643939999999V77.4650366" stroke="#6a9ea0" stroke-width=".9"/><circle cx="570.9956592342949" cy="71.18073799999999" r="2.35" fill="#00776c"/><path d="M571.0055870834997,63.832904V80.59436000000001" stroke="#6a9ea0" stroke-width=".9"/><circle cx="571.0055870834997" cy="72.213632" r="2.35" fill="#00776c"/><path d="M580.2184567219738,58.2049694V70.6106786" stroke="#6a9ea0" stroke-width=".9"/><circle cx="580.2184567219738" cy="64.407824" r="2.35" fill="#00776c"/><path d="M580.2283853434385,73.63834399999999V91.83179600000001" stroke="#6a9ea0" stroke-width=".9"/><circle cx="580.2283853434385" cy="82.73507000000001" r="2.35" fill="#00776c"/><path d="M580.2520181303707,55.96644559999999V69.0680984" stroke="#6a9ea0" stroke-width=".9"/><circle cx="580.2520181303707" cy="62.517272" r="2.35" fill="#00776c"/><path d="M580.2619466691224,43.23995239999999V58.414655599999996" stroke="#6a9ea0" stroke-width=".9"/><circle cx="580.2619466691224" cy="50.827304" r="2.35" fill="#00776c"/><path d="M586.4548913266053,57.24196760000002V75.15824839999999" stroke="#6a9ea0" stroke-width=".9"/><circle cx="586.4548913266053" cy="66.200108" r="2.35" fill="#00776c"/><path d="M600.2298602941939,51.40376959999998V66.6663824" stroke="#6a9ea0" stroke-width=".9"/><circle cx="600.2298602941939" cy="59.03507599999999" r="2.35" fill="#00776c"/><path d="M600.2634255816497,56.70925819999999V71.4654578" stroke="#6a9ea0" stroke-width=".9"/><circle cx="600.2634255816497" cy="64.087358" r="2.35" fill="#00776c"/><path d="M600.273350357357,51.710492900000006V62.0380991" stroke="#6a9ea0" stroke-width=".9"/><circle cx="600.273350357357" cy="56.874296" r="2.35" fill="#00776c"/><path d="M600.8103116964021,44.51407759999999V57.474514400000004" stroke="#6a9ea0" stroke-width=".9"/><circle cx="600.8103116964021" cy="50.994296" r="2.35" fill="#00776c"/><path d="M600.8339445392414,48.921752600000005V68.14455139999998" stroke="#6a9ea0" stroke-width=".9"/><circle cx="600.8339445392414" cy="58.533151999999994" r="2.35" fill="#00776c"/><path d="M609.2868019591938,53.860458799999996V63.57642920000001" stroke="#6a9ea0" stroke-width=".9"/><circle cx="609.2868019591938" cy="58.718444000000005" r="2.35" fill="#00776c"/><path d="M629.2242081476863,67.22744780000001V104.6034362" stroke="#6a9ea0" stroke-width=".9"/><circle cx="629.2242081476863" cy="85.91544200000001" r="2.35" fill="#00776c"/><path d="M637.0141771852805,60.4373378V72.22126220000001" stroke="#6a9ea0" stroke-width=".9"/><circle cx="637.0141771852805" cy="66.3293" r="2.35" fill="#00776c"/><path d="M641.8406224783869,45.84317780000001V58.56939019999998" stroke="#6a9ea0" stroke-width=".9"/><circle cx="641.8406224783869" cy="52.206284" r="2.35" fill="#00776c"/><path d="M646.4505833438247,50.11968416V60.708443839999994" stroke="#6a9ea0" stroke-width=".9"/><circle cx="646.4505833438247" cy="55.41406399999999" r="2.35" fill="#00776c"/><path d="M646.4742166969249,47.147184800000005V61.89305120000001" stroke="#6a9ea0" stroke-width=".9"/><circle cx="646.4742166969249" cy="54.520118000000004" r="2.35" fill="#00776c"/><path d="M654.3000237872443,61.460949799999995V87.70665020000001" stroke="#6a9ea0" stroke-width=".9"/><circle cx="654.3000237872443" cy="74.5838" r="2.35" fill="#00776c"/><path d="M654.3099556777365,58.04345600000001V71.33380400000001" stroke="#6a9ea0" stroke-width=".9"/><circle cx="654.3099556777365" cy="64.68863000000002" r="2.35" fill="#00776c"/><path d="M656.8848566249267,51.06694639999999V68.7872216" stroke="#6a9ea0" stroke-width=".9"/><circle cx="656.8848566249267" cy="59.927083999999994" r="2.35" fill="#00776c"/><path d="M666.4042964641026,39.7637972V52.08622279999999" stroke="#6a9ea0" stroke-width=".9"/><circle cx="666.4042964641026" cy="45.925009999999986" r="2.35" fill="#00776c"/></svg><p class="small">Gaia RVS 实测速度（km/s）随观测年份的变化。竖线表示单次形式误差，两图纵轴范围不同。</p><h2>第一颗的关键问题是短周期解与长期漂移能否共存</h2>
<p>3675257498632709248 有 5 次 RAVE、4 次 APOGEE 和 30 次 Gaia RVS 观测，跨度达 10.76 年。NSS 给出 1,655 ± 70 天的轨道，OpenOrbit 最佳拟合为 1,645 天。短轨道本身无法解释 RV。加入外伴星后可以拟合，但总证据仍低于单长周期模型。短轨道解释的天测弯曲越多，外伴星加速度就越需要指向视线方向。</p>
<h2>第二颗最需要独立仪器复测</h2>
<p>1956818887114347904 的 66 次 RV 都来自 Gaia。两颗星的稳健斜率都约为 +0.815 km/s/年。每次删去一个年度后，第一颗的斜率范围为 +0.734 至 +0.849，第二颗为 +0.702 至 +0.924。同天区对照星的斜率中位数均小于 +0.021 km/s/年。两颗星的漂移均难以由简单的公共零点漂移解释。</p>
<aside class="warn"><strong>建议先用同一台高分辨率光谱仪追踪两颗星的斜率变化。</strong>结合高分辨率成像检查光心与主星的差异。单次新测量不足以区分仪器零点、线性漂移和轨道转折。</aside>""")
src+=frame(2,'初筛　/　34 源的统计模型','怎样区分真实加速度和假周期？',"""
<p class="intro">34 个源都有可重复的天测弯曲。当前没有充分证据把其中任何一颗的全部异常归因于仪器误差。下面的分组用于确定复核顺序，不能当作伴星检出率。</p>
<table><tr><th>分类</th><th>个数</th><th>主要依据及处理</th></tr>
<tr><td>V　双通道优先</td><td>2</td><td>天测与 RV 一致支持加速度，整组删除后漂移仍在。</td></tr>
<tr><td>A　天测弧段</td><td>19</td><td>保留为候选。仅凭弯曲无法确定周期、质量或伴星性质。</td></tr>
<tr><td>T　需要重查</td><td>3</td><td>RV 依赖单组观测，或仍需考虑较短周期的解。</td></tr>
<tr><td>B　附近有分辨伴星</td><td>4</td><td>邻星相距约 3.0–3.6 角秒，优先检查混光和多体模型。</td></tr>
<tr><td>G　系统误差风险</td><td>3</td><td>扫描几何敏感或 NSS 拟合欠佳，复查逐 CCD 残差。</td></tr>
<tr><td>W　证据相对较弱</td><td>3</td><td>轨道相对匀速模型的天测对数证据增益低于 10。</td></tr></table>
<h2>三类容易误判的例子</h2>
<p><b>09 号</b>的首批 9 次速度测量来自同一组。删除这组后，RV 对轨道的对数证据增益从 +7.6 降到 −0.5。<b>15 号</b>控制扫描几何后，弯曲带来的加权残差平方和改善从约 121 降至 26。<b>32 号</b>加入扫描角和视场项后，弯曲模型又改善约 73。三者都不能据此认定为纯假信号。</p>
<h2>第一轮模型与交叉验证</h2>
<p>重新拟合 2,858 次过境的沿扫描方向坐标，使用实际历元、扫描角和视差因子。周期在 10 天至 100 年取对数均匀先验，偏心率在 0 至 0.9 均匀分布，联合拟合位置、自行、视差、扫描角和视场项。轨道模型与匀速、加速度及加速度随时间变化的模型比较。另对 1,249 个观测组逐组留出，34 个源的弯曲模型总预测误差均下降。</p>
<p>查到 704 次 RV，含 Gaia RVS 667 次及地面 37 次。每台仪器独立设置零点，扣除同一源同一仪器仅有一个历元的 6 次观测，22 个源的 698 次 RV 实际约束轨道形状。Hipparcos 两版星表按自行传播后均未匹配，未加入历史天测。NSS 和 OpenOrbit 仅作对照。</p>
<h2>需要保留的限制</h2>
<p>初筛中，两颗优先源的 RV 相对于常速模型分别增加 25.6 和 15.4 个自然对数证据单位。换成“天测多项式弧段加独立 RV 趋势”作比较，联合轨道的证据差变为 −2.6 和 −0.5。数据支持加速度，尚不能证明两种运动来自同一颗伴星。</p>
<p>第一颗若对 APOGEE 与 RAVE 相对 Gaia 的零点分别施加 0.5 和 1 km/s 的高斯先验，周期中位数从 22.7 年移至 29.0 年。第二颗若将轨道系数先验的尺度上限缩小十倍，中位数从 28.7 年降至 20.9 年。</p>
<p class="small">周期上限改成 50 年后，8 个源的周期中位数降低超过 25%。没有可靠的完整轨道。完整先验、证据比较及速度曲线见英文报告第 30–37 页。<a href="https://github.com/phillippro/Gaia-DR4/tree/main/gjcc-multipeak/ai4gaia/refit34">查看 GitHub 代码、数据与逐源表</a></p>""")
labels=dict(A='天测弧段',V='双通道优先',G='系统误差风险',B='分辨邻星',W='证据较弱',T='重查周期')
for half in [0,1]:
 t='<p class="small">编号按原始 CSV 顺序排列。天测与 RV 栏分别给出过境数和实际约束速度变化的历元数。Δln Z 为轨道模型相对于含扫描角项的单星模型的天测对数证据增益。周期以年为单位。</p>'
 t+='<table class="many"><tr><th>序</th><th>Gaia DR4 source_id</th><th>天测</th><th>RV</th><th>Δln Z</th><th>16%</th><th>50%</th><th>84%</th><th>复核类别</th></tr>'
 for r in data[half*17:half*17+17]:
  i=int(r['idx']);g=r['group'];txt=labels[g] if i!=9 else '早期 RV 敏感'
  fields=[f'{i:02d}',r['source_id'],r['al'],r['rv'],f"{float(r['lnB_ast']):.1f}"]+[f"{float(r[k])/365.25:.1f}" for k in ['P16_d','P50_d','P84_d']]+[g+'　'+txt]
  t+='<tr class="'+g.lower()+'">'+''.join('<td>'+x+'</td>' for x in fields)+'</tr>'
 t+='</table>'
 if not half:
  t+='<h2>怎样读这些数字</h2><p>Δln Z 很大表明匀速运动难以解释观测，仍须与无完整轨道约束的加速度模型比较。例如 02 号的天测增益很大，轨道相对于三次曲线的优势却很小。10 号的 NSS 周期为 1,536 ± 66 天，应保留更短的轨道备选。</p><aside><b>避免把后验中位数写成测得的轨道周期。</b>本轮 34 个源的 84% 与 16% 分位数之比都超过 2。周期、光心半长轴和轨道倾角的相关性会进一步放大质量估计的不确定性。</aside>'
 else:
  t+='<h2>下一颗值得补测的天测目标</h2><p><b>33 号　1261146777727192704</b> 的天测轨道相对三次曲线改善约 4.9 个对数证据单位。加入 RV 后优势降至约 3.2。优先寻找速度曲线转折，或用高分辨率成像检验分辨伴星，暂不列为双通道确认。</p><aside><b>注意样本选择。</b>这 34 个源是因搜索碰到边界而入选的特殊样本。26 个源有 NSS 天测加速度解，另有 3 个轨道解。OpenOrbit 收录了 6 个，全部有长周期半长轴显著性警告。这些解与本次分析使用了相同的 Gaia 观测。</aside>'
 t+='<p class="small">数据来源　ESA / Gaia / DPAC、Hipparcos、OpenOrbit、SDSS、LAMOST、RAVE、CDS/VizieR。</p>'
 src+=frame(3+half,'初筛结果　/　'+['上','下'][half],'逐源复核结果　'+['01–17','18–34'][half],t)
# Follow-up. All table values and illustrations below are from the archived summaries.
import math, gzip
def readtab(fn):
 with open('results/'+fn+'.csv') as f:return list(csv.DictReader(f))
def pick(job,case='direct',test='base'):
 return next(r for r in fits if r['job']==job and r['test']==test and r['case']==case)
def q(r,key='out_m',n=2,sign=False):
 def v(j):return format(float(r[key+str(j)]),('+' if sign else '')+'.'+str(n)+'f').replace('-','−')
 return v(50)+'（'+v(16)+' 至 '+v(84)+'）' if sign else v(50)+'（'+v(16)+'–'+v(84)+'）'
def table(cols,rows):
 return '<table class="trim"><tr>'+''.join('<th>'+c+'</th>' for c in cols)+'</tr>'+''.join('<tr>'+''.join('<td>'+str(c)+'</td>' for c in r)+'</tr>' for r in rows)+'</table>'
def add(n,tag,title,body):return frame(n,tag,title,'<div class="detail">'+body+'</div>')
def logb(l,h): return float(l['logZ'])-float(h['logZ'])
def ci(r):return '%.2f–%.2f'%(float(r['out_m_q025']),float(r['out_m_q975']))
def prob(r,k):return '%.1f%%'%(100*float(r[k]))
fits=readtab('joint');seeds=readtab('seeds')
l,h,b,lm,hm,bm=map(pick,['12L_dark','12H_dark','17L_dark','12L_ms','12H_ms','17L_ms'])
hs=pick('12H_dark','direct30')
for idx,t in [('12',l),('17',b)]:
 for key,s,n in [('M','out_m',2),('P','out_P',1)]:
  src=src.replace('@'+idx+key+'@',q(t,s,n))
def graph_mass():
 rows=[('12   L',l),('12   H',h),('12   H+',hs),('17   L',b),('17   L / MS',bm)]
 svg='<svg width="100%" viewBox="0 0 670 180" xmlns="http://www.w3.org/2000/svg">'
 def x(m):return 107+494*math.log(m/.15)/math.log(5/.15)
 for t in [.2,.3,.5,.8,1.,1.5,2.,3.,4.,5.]:
  svg+=f'<path d="M{x(t)},4v143" stroke="#dae5e9"/><text x="{x(t)}" y="166" fill="#445c70" font-size="12" text-anchor="middle">{t:g}</text>'
 for i,(name,r) in enumerate(rows):
  y=17+i*28;col=['#05796f','#206291','#b2592d','#05796f','#206291'][i]
  a,c,d,e,f=[x(float(r['out_m'+k])) for k in ['_q025','16','50','84','_q975']]
  svg+=f'<text x="3" y="{y+4}" font-size="13" fill="{col}" font-weight="700">{name}</text><path d="M{a},{y}H{f}" stroke="{col}" stroke-width="1.4"/><path d="M{c},{y}H{e}" stroke="{col}" stroke-width="6" stroke-linecap="round"/><circle cx="{d}" cy="{y}" r="4.4" fill="white" stroke="{col}" stroke-width="2"/><text x="660" y="{y+4}" text-anchor="end" font-size="13" fill="{col}">{float(r["out_m50"]):.2f}</text>'
 return svg+'</svg>'
src+=add(5,'物理拟合　/　结果总览','倾角能约束质量，短弧仍允许多种周期',f"""
<p class="intro"><b>两颗星的漂移都指向恒星量级的长周期伴星。</b>下面的质量已利用轨道倾角，表示所选模型下的三维动力学质量。两颗星都未覆盖完整的长周期轨道，不能把数值当作独立确证的质量。</p>
<h2>同一条三维轨道同时解释天测和速度</h2>
{table(['源与假设','外周期（年）','外伴星质量（太阳质量）','倾角（度）'],[[a,q(t,'out_P',1),q(t),q(t,'out_inc',1)] for a,t in [('12　单长周期 L',l),('12　内外双轨 H',h),('12　双轨 H+',hs),('17　单长周期 L',b),('17　主序星 L / MS',bm)]])}
<p class="small">行内为中位数与中央 68% 区间。L 和 H 默认伴星在 G 波段不贡献光。H+ 将内伴星质量下限从 0.005 提至 0.030 个太阳质量，用来测试较大的内轨道。MS 要求伴星比巨星主星轻，并估计其光度。</p>
<h2>图 1　外伴星动力学质量（太阳质量，对数刻度）</h2>
{graph_mass()}
<p class="small">圆点为中位数，粗线与细线分别是中央 68% 和 95% 区间。每一行都是条件后验。H+ 的大质量尾部接近 5 个太阳质量的先验上限，对该上限和采样的依赖很强。</p>
<aside><b>12 号的单伴星质量约束最有用。</b>95% 区间为 {ci(l)} 个太阳质量。单轨模型下倾角集中在约 110°，近乎正面的轨道难以解释 RV。加入自由的内侧短轨道后，外伴星的质量区间扩大到 {ci(h)} 个太阳质量。</aside>
<h2>17 号仍有显著的质量与周期退化</h2>
<p>单暗伴星的 95% 区间为 {ci(b)} 个太阳质量。暗伴星模型中约 {100*(1-float(b['prob_out_below_1.4'])):.0f}% 的权重高于 1.4 个太阳质量。该比例依赖先验和误差模型，不能解释为中子星或黑洞概率。两种光度假设的对数证据仅相差 {logb(b,bm):.2f}。</p>
""")
def evid(a,b,label):
 v=logb(a,b);return [label,f'{v:+.2f}',f'{math.exp(v):.1f} ∶ 1',q(a),q(b)]
zz=readtab('12S_dark_replicas')[0];z1=readtab('12L_dark_replicas')[0]
src+=add(6,'12 号　/　3675257498632709248','NSS 短轨道还需要一个外伴星吗？',f"""
<p class="intro"><b>假如 NSS 短轨道成立，仍需要另一个长期速度分量。</b>让内轨自由变化后，单长周期模型获得的支持略强。现有数据既没有确认内伴星，也不能将它排除。</p>
<h2>第一步　固定 NSS 解，检查还剩什么信号</h2>
<p>采用 NSS 的 1,654.9 天、偏心率 0.641、倾角 134.1° 和光心半长轴 0.1744 mas。以 1.888 mas 的校正视差、1.10 个太阳质量的主星和无光内伴星换算，得到约 <b>38.5 个木星质量</b>及 0.568 km/s 的 RV 半振幅。这个数值把全部短周期光心信号都归给内伴星。</p>
{table(['诊断量','原始拟合','扣除名义短轨后','物理解释'],[['天测 χ²，匀速基线','269.21','57.13','短轨已吸收大部分弯曲'],['天测 χ²，允许加速度','97.71','56.78','额外改善仅 0.35'],['RVS 斜率，km/s/年','+0.823 ± 0.098','+0.749 ± 0.098','仍有显著的视向加速度']])}
<p class="small">上表采用较合适的升交点，另一分支仍有 +0.898 km/s/年。固定名义短轨与斜率并假设恒定加速度时，残余天测容许的加速度方向距视线约 6° 以内。该几何估算未传播内轨误差，不能当成轨道倾角上限。</p>
<h2>第二步　从逐历元数据重拟合，不重复使用 NSS 似然</h2>
{table(['对比条件','Δln Z','证据比','L 质量','双轨外伴星质量'],[evid(l,h,'暗伴星'),evid(lm,hm,'主序光度'),evid(pick('12L_dark','directfree'),pick('12H_dark','directfree'),'自由零点'),evid(pick('12L_dark','directrvs'),pick('12H_dark','directrvs'),'仅 Gaia'),evid(l,hs,'暗伴星，H+')])}
<p class="small">Δln Z = ln Z(L) − ln Z(双轨)，正值支持 L。每一行都在相同数据和零点约定下作比较。质量单位为太阳质量。独立嵌套采样给出 L 相对于单独短轨 S 的 Δln Z 约为 {logb(z1,zz):.1f}。S 的周期中位数靠近搜索上限。</p>
<aside><b>双轨拟合没有独立恢复原 NSS 振幅。</b>H 的内侧光心半长轴为 {q(h,'in_a0',3)} mas，只有约 {prob(h,'frac_i_a0_NSS')} 落在 NSS 振幅的 ±2σ 内。同时满足周期、偏心率、振幅三个 ±2σ 窗口的约占 {prob(h,'frac_i_NSS')}。这是重叠比例，不能当作 NSS 轨道为真的概率。</aside>
<p>H 的内侧质量中位数约 {float(h['in_m50'])*1047.35:.1f} 个木星质量，靠近人为设置的下限。改用 H+ 后，内侧中位数升到约 {float(hs['in_m50'])*1047.35:.0f} 个木星质量，外侧也移向更长周期。<b>两者都不能作为内伴星的质量测量。</b></p>
""")
def zerocheck():
 out=[]
 for nm,cs,tag in [('基准零点','direct','base'),('采用场星零点中心','direct','field'),('零点先验宽度加倍','direct','broad'),('去掉两次 APOGEE 警告观测','direct','no_early_APO'),('各仪器零点完全独立','directfree','base'),('只保留 Gaia RVS','directrvs','base')]:
  y=pick('12L_dark',cs,tag);o=pick('12H_dark',cs,tag)
  out.append([nm,q(y,'out_P',1),q(y),f'{logb(y,o):+.2f}'])
 return table(['光谱处理','外周期（年）','伴星质量（太阳质量）','Δln Z'],out)
src+=add(7,'12 号　/　速度定标与主星','地面速度能把轨道约束到什么程度？',f"""
<p class="intro">沿用 60 次 Gaia 天测过境，分别改变 39 次 RV 的处理。早期地面速度把单轨周期中位数从约 20 年推向 27 年。完全移除地面数据后，低质量恒星伴星仍是合理解释。</p>
<h2>三台仪器观测同一颗星，要分别估计零点</h2>
<p>RAVE 的 5 个历元集中在 2009 年，APOGEE 的 4 个历元集中在 2012 年，再加上 30 次 Gaia RVS。多个数据发布版包含同一批曝光，已去重。总跨度为 10.76 年。仪器与年代高度相关，若强制统一零点，会把部分零点差异解释成轨道曲率。</p>
{table(['相对 Gaia RVS','场星数','场星中位数 / 散布','零点先验','L 零点后验'],[['APOGEE','62','+0.009 / 0.353','0 ± 0.50',q(l,'APOGEE',2,True)],['RAVE','41','−0.329 / 0.641','0 ± 1.00',q(l,'RAVE',2,True)]])}
<p class="small">单位均为 km/s。偏移定义为仪器读数减去同一时刻的 Gaia 标度速度。场星散布为稳健估计，包含恒星自身变化。基准拟合保留较宽先验，场星只在敏感性测试中改变先验中心。</p>
<h2>零点与观测筛选如何改变单轨解</h2>
{zerocheck()}
<p class="small">最后一列仍是同一行内 L 相对 H 的对数证据差。完全自由和仅 Gaia 两行均重新采样。其他变体用基准后验重加权。前两次 APOGEE 观测的 STARFLAG 为 512，剔除后结果变化有限。</p>
<h2>星震信息比单一测光质量更有用</h2>
<p>与 APO-K2 记录 3386 的 Gaia 标识和 APOGEE 名称均匹配。EPIC 228758894 的星震质量为 <b>1.10 ± 0.05</b> 个太阳质量，半径为 5.05 ± 0.07 个太阳半径。采用 1.10 ± 0.07 的截断高斯先验，为星震标度预留额外误差。光谱 DistMass 给出的约 1.10–1.16 与之相容。</p>
<aside class="warn"><b>主星质量也会改变结论。</b>Gaia 的 XP 与 RVS 演化拟合分别给出 1.68 和 0.98 个太阳质量，两者均带警告。若改用 1.677 ± 0.17 的 XP 先验，独立嵌套采样给出的单暗伴星质量为 {q(readtab('12L_dark_posterior')[1])} 个太阳质量。多个目录共享光谱和视差，不能将它们当成独立测量相乘。</aside>
""")
low,zero,ind=[pick('17L_dark',case) for case in ('directlow','directzero','directrho')]
def lum():
 return table(['17 号的假设','主星质量','外伴星质量','外周期（年）'],[[k,f"{float(r['m150']):.2f}",q(r),q(r,'out_P',1)] for k,r in [('暗伴星，不限质量顺序',b),('暗伴星，要求比主星轻',pick('17L_dark',test='mass_order')),('发光主序伴星，要求比主星轻',bm),('主序伴星，速度也按光度加权',pick('17L_ms',test='blended_RV')),('暗伴星，低主星质量先验',low),('暗伴星，忽略同组误差相关',ind),('暗伴星，不应用暂定视差改正',zero),('暗伴星，扣除天测公共残差',pick('17L_dark',test='common'))]])
src+=add(8,'17 号　/　1956818887114347904','高质量尾部取决于哪些假设？',f"""
<p class="intro">17 号有 163 次 Gaia 天测过境和 66 次 RVS，缺少独立地面 RV。主星质量以 Gaia XP 的 1.31 和光谱的 1.48 个太阳质量为参考，取 1.40 ± 0.20。改用 0.95 ± 0.20 可覆盖较低的文献估计。</p>
<h2>天测观测的是光心，速度通常更接近主星</h2>
<div class="ct">α₀ = ϖ · a<sub>rel</sub> · |B − β|　　 B = M₂ / (M₁ + M₂)　　 β = F₂ / (F₁ + F₂)</div>
<p>相对轨道半长轴以 au 表示，视差与光心半长轴均用 mas。模型保留 B − β 的符号。按系统绝对 G 星等和主序质量光度关系估计 β，L / MS 的中位光占比在 12 号约为 {100*float(lm['out_beta50']):.2f}%，在 17 号约为 {100*float(bm['out_beta50']):.2f}%。假设光谱完全混合且采用相同的 G 波段光比，只是对极端情况的近似。</p>
<h2>分别改变质量顺序、光度、主星先验和天测处理</h2>
{lum()}
<p class="small">质量用太阳质量表示，主星一栏为后验中位数。各行仅改变所列条件。第 2 行对暗伴星后验施加质量顺序，第 3 行重新采样。后四行均相对第 1 行。无视差改正是极端测试，不代表对零点的最佳估计。</p>
<aside><b>主要差异来自对伴星质量范围的限制。</b>只要求暗伴星较轻，质量中位数就从 1.06 降至 0.80。进一步引入主序光度后，仍约为 0.80。当前无法靠这两个模型的差异判定伴星是否发光，也没有足够依据把它列为致密天体。</aside>
<h2>先解决系统误差，再解释高质量解</h2>
<p>17 号的天测误差尺度为 {q(b,'astscale')} 倍，明显高于 12 号的 {q(l,'astscale')} 倍。应重查同组扫描残差、视差偏置和邻源污染。基准模型未拟合演化双巨星、真实混合光谱或多体相互作用。独立高分辨率光谱可检查双线，并建立稳定的速度基准。</p>
""")
ld=pick('12L_dark','directdeep')
hd=pick('12H_dark','directdeep')
src+=add(9,'复核方法　/　推断与数值检查','怎样判断模型之间的差异是否可信？',f"""
<p>逐历元数据只计入一次。两颗星均未匹配到 Hipparcos 天测。短周期区间参考 NSS 选取，模型证据仅比较这组预先指定的解释。双轨额外质量和轨道参数都要积分，不能只比较最佳拟合的 χ²。</p>
<h2>轨道与先验</h2>
{table(['模型或参数','分布与处理'],[['长轨 L','周期 6–120 年，质量 0.01–5 个太阳质量，均取对数均匀分布。'],['短轨 S','周期 1,300–2,050 天，质量 0.005–1.1 个太阳质量，同上。'],['双轨 H / H+','内外分别采用 S 和 L。H+ 把内侧下限提高至 0.030 个太阳质量。'],['相位与取向','两轨均为各向同性，平近点角均匀，偏心率在 0–0.85 均匀。'],['主星与光度','主星质量截断在 0.6–2.3 个太阳质量。MS 采用经验主序 G 星等。']])}
<p>H 用雅可比坐标叠加两条开普勒轨道。外轨中心为内对的质心。内轨光比相对内对，外轨光比相对全系统。按 Mardling–Aarseth 经验判据筛选，重新归一化先验。约 26% 的 H 暗伴星先验通过，未做长期 N 体稳定性验证。</p>
<h2>数据似然</h2>
<p><b>天测</b>　以 J2017.5 为参考，轨道按实际扫描角投影，轨道尺度与视差共用同一距离。采用暂定视差偏置 −0.0574 和 −0.0588 mas。积分消去位置、自行、视差、三倍扫描角谐波与视场项。按相邻过境时间间隔分组，组内不超过 0.30 天，基准相关系数取 0.25。误差倍率取 0.6–10 的对数均匀先验。</p>
<p><b>速度</b>　使用主星同一轨道的视向导数。Gaia、APOGEE、RAVE 的附加误差底分别是 0.30、0.15、1.0 km/s，按方差相加。边缘化系统速度和相对零点。另用 24 点对数网格积分 0.02–10 km/s 的公共额外散布。</p>
<h2>不同采样的复现程度</h2>
{table(['12 号暗伴星','L 质量','H 外伴星质量','Δln Z（L − H）'],[['3 × 4,096 粒子',q(l),q(h),f'{logb(l,h):+.2f}'],['3 × 6,144 粒子',q(ld),q(hd),f'{logb(ld,hd):+.2f}']])}
<p>序贯蒙特卡洛每轮分别做 16 和 28 次更新，按各次证据合并。首组的三次配对 Δln Z 约为 1.75、0.48、1.29，H 外伴星的质量中位数从 0.48 到 0.72。独立 Nautilus 嵌套采样给出的单暗伴星中位数为 0.43 和 1.06 个太阳质量。<b>证据比只能按量级解读。</b></p>
<p class="small">基准主分析采用首组，第二组单列交叉检验。低重叠的重加权结果不用于主结论。系统误差、未建模伴星和样本选择不包含在所报区间内。不同观测集、不同平坦零点约定的绝对 ln Z 不能横向比较。</p>
""")
fc=readtab('velocity_forecast')
def future(key,yr):return next(r for r in fc if r['job']==key and int(float(r['year'])*4)==yr*4)
def plot():
 s='<svg width="100%" viewBox="0 0 665 205" xmlns="http://www.w3.org/2000/svg">'
 for j,(label,key,col) in enumerate([('L　单长周期','12L_dark','#00776c'),('H　短轨加外伴星','12H_dark','#ad5126')]):
  left=39+j*333
  def x(y):return left+269*(float(y)-2027)/3
  def y(v):return 70-float(v)*44
  s+=f'<text x="{left}" y="15" font-size="13" font-weight="bold" fill="{col}">{label}</text>'
  for v in [-2,-1,0,1]:
   yy=y(v);s+=f'<path d="M{left},{yy}h269" stroke="{("#7993a1" if v==0 else "#dce7e8")}" /><text x="{left-8}" y="{yy+4}" fill="#466174" font-size="12" text-anchor="end">{v}</text>'
  for yr in range(2027,2031):
   s+=f'<text x="{x(yr)}" y="197" text-anchor="middle" font-size="12" fill="#466174">{yr}</text>'
  z=[r for r in fc if r['job']==key and 2027<=float(r['year'])<=2030]
  points=lambda rows,k:' '.join(f"{x(r['year']):.2f},{y(r['delta_v_'+k]):.2f}" for r in rows)
  s+=f'<polygon points="{points(z,"16")} {points(z[::-1],"84")}" fill="{col}" fill-opacity="0.17"/><polyline points="{points(z,"50")}" fill="none" stroke-width="2.5" stroke="{col}"/>'
 return s+'</svg>'
obs=readtab('observed');models=readtab('model_velocity')
def observed_plot():
 s='<svg width="100%" viewBox="0 0 670 365" xmlns="http://www.w3.org/2000/svg">'
 for j,(label,key,col) in enumerate([('12 号    单长周期 L','12L_dark','#00776c'),('12 号    短轨加外伴星 H','12H_dark','#b85e29'),('17 号    单长周期 L','17L_dark','#00776c'),('17 号    天测残差 / 单点误差','17L_dark','#265777')]):
  left=36+(j%2)*337;top=27+(j//2)*184
  aob='RV' if j!=3 else 'AL'
  y0,y1,yt= [(-6,2.5,[-6,-4,-2,0,2]),(-6,2.5,[-6,-4,-2,0,2]),(-35,-22,[-34,-31,-28,-25,-22]),(-3.5,3.5,[-3,-1.5,0,1.5,3])][j]
  x0=2009 if j<2 else 2014.4
  def x(t):return left+274*(float(t)-x0)/(2020.25-x0)
  def y(v):return top+128*(y1-float(v))/(y1-y0)
  s+=f'<text x="{left}" y="{top-13}" font-weight="bold" font-size="13" fill="{col}">{label}</text>'
  for v in yt:
   yy=y(v);s+=f'<path d="M{left},{yy}h274" stroke="{("#7d96a1" if v==0 else "#deeaed")}"/><text x="{left-7}" y="{yy+4}" text-anchor="end" font-size="11" fill="#475f6e">{v}</text>'
  for t in ([2009,2012,2015,2018,2020] if j<2 else [2015,2016,2017,2018,2019,2020]):
   s+=f'<text x="{x(t)}" y="{top+146}" font-size="11.5" fill="#476276" text-anchor="middle">{t}</text>'
  if j!=3:
   z=[v for v in models if v['job']==key]
   points=lambda rows,k:' '.join(f"{x(r['year']):.2f},{y(r['v'+k]):.2f}" for r in rows)
   s+=f'<polygon points="{points(z,"16")} {points(z[::-1],"84")}" fill="{col}" fill-opacity=".18"/><polyline points="{points(z,"50")}" fill="none" stroke-width="2.25" stroke="{col}"/>'
  for r in obs:
   if r['job']!=key or r['series']!=aob:continue
   xx=x(r['year'])
   if j==3:
    s+=f'<circle cx="{xx}" cy="{y(r["oc_over_err"])}" r="1.9" fill="#245471" opacity=".72"/>'
   else:
    c={'GaiaRVS':'#173d55','RAVE':'#b45019','APOGEE':'#7448a2'}[r['inst']]
    v=float(r['observed'])-float(r['offset50']);er=float(r['err_input'])
    s+=f'<path d="M{xx},{y(v-er)}V{y(v+er)}" stroke="{c}" stroke-width=".75" opacity=".52"/><circle cx="{xx}" cy="{y(v)}" r="2.3" fill="{c}"/>'
 return s+'</svg>'
def residual_row(job,title):
 v=[title]
 for typ in ['AL','RV']:
  r=[a for a in obs if a['job']==job and a['series']==typ]
  v+=[format(math.sqrt(sum(float(a['oc50'])**2 for a in r)/len(r)),'.4f' if typ=='AL' else '.3f'),format(max(abs(float(a['oc_over_err'])) for a in r),'.2f')]
 return v
src+=add(10,'原始观测　/　拟合诊断','两种轨道都能重现已有的速度曲线',f"""
<p>各面板采用实际观测时间。对 12 号，橙色为 RAVE，紫色为 APOGEE，深蓝为 Gaia RVS。地面速度各自扣除相应模型的零点中位数，因此两张图中地面点的位置略有不同。17 号只有 Gaia 光谱。</p>
<h2>图 2　逐历元 RV（km/s）与 17 号的沿扫描残差</h2>
{observed_plot()}
<p class="small">实线为 Gaia 速度标度上的后验中位数，色带表示轨道与系统速度的中央 68% 区间。竖线为原始单次形式误差，未加噪声底。右下图为扣除轨道、位置、自行、视差及扫描项后的残差，已按单次天测误差及拟合倍率缩放。</p>
<h2>观测减模型的残差有多大？</h2>
{table(['暗伴星模型','天测 RMS（mas）','天测最大 |残差|/σ','RV RMS（km/s）','RV 最大 |残差|/σ'],[residual_row(k,a) for k,a in [('12L_dark','12　L'),('12H_dark','12　H'),('17L_dark','17　L')]])}
<p class="small">按每个历元残差的后验中位数计算未加权均方根。分母为包含误差倍率或噪声底与额外散布的单点误差。天测线性项在每一抽样点用广义最小二乘消去。各点相关，不能把最大值当成独立异常检验。</p>
<aside><b>12 号的两个模型在观测期内很难分开。</b>加入内轨只把天测残差均方根降低约 0.0002 mas，速度残差降低约 0.016 km/s。这些是样本内残差，不能据此确认短周期信号。真正有区分力的是新历元的速度变化。</aside>
""")
src+=add(11,'后续观测　/　可检验的预言','优先测量 12 号的速度是否已经转向',f"""
<p class="intro">两颗星在 Gaia 观测期间的速度均上升。若在 2027 年建立同一光谱仪的新基准，之后的速度差就能抵消一个常数零点，检验长期漂移是否已经反转。</p>
<h2>图 3　12 号相对于 2027.0 的速度变化（km/s）</h2>
{plot()}
<p class="small">实线为每个季度的后验中位数，色带为中央 68% 区间。仅含轨道速度差，未加未来测量误差、仪器漂移和恒星活动。两图共用相同尺度。日期以儒略年表示，可在实际可见季按真实历元重算。</p>
{table(['暗伴星模型','2028.0 相对 2027.0','2029.0 相对 2027.0','到 2028.0 仍上升'],[[a,q(future(k,2028),'delta_v_',2,True),q(future(k,2029),'delta_v_',2,True),prob(future(k,2028),'fraction_rising')] for a,k in [('12　L','12L_dark'),('12　H','12H_dark'),('17　L','17L_dark')]])}
<aside><b>对 12 号，持续上升比普通下降更有辨别力。</b>若到 2028 年同季仍能测到显著正速度差，单轨 L 会面临更大压力。若下降约 0.5 km/s，两种模型都允许，需要继续看曲率。17 号的预测跨过零，适合先建立独立的光谱时间序列。</aside>
<h2>建议的首轮观测</h2>
<p>每颗星在首个可见季安排 3–4 个相隔数周的历元，次年同季重复。优先保证长期零点稳定在 0.1 km/s 以内，保存标准星、交叉相关函数、谱线平分线及活动指标。若发现第二套谱线，应以双星光谱重新拟合光比。该节律是观测建议，尚未通过注入恢复确定最少历元数。</p>
<h2>数据来源与复验入口</h2>
<p class="small">ESA / Gaia / DPAC 逐历元过境、Gaia RVS、NSS、SDSS APOGEE DR17、RAVE DR6。主星采用 <a href="https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/167/208/table1">Warfield 等（2024）APO-K2 II 表 1</a>。主序光度参考 <a href="https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt">Pecaut 与 Mamajek 矮星序列</a>。经验稳定性判据见 Mardling &amp; Aarseth（2001）。</p>
<p class="small"><a href="https://github.com/phillippro/Gaia-DR4/tree/main/gjcc-multipeak/ai4gaia/refit34/physical">GitHub　物理模型、逐次采样与质量后验</a>　　 <a href="https://github.com/phillippro/Gaia-DR4/blob/main/gjcc-multipeak/ai4gaia/refit34/physical/results/velocity_forecast.csv">2026.5–2031.5 速度预报表</a></p>
""")
Path('output').mkdir(exist_ok=True)
HTML(string=src+'</body></html>').write_pdf('output/AI4Gaia_34_Refits_CN.pdf')
