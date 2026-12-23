"""Render the nine-page update and append the preserved two survey reports."""
from pathlib import Path
from weasyprint import HTML
import fitz
import numpy as np
import pandas as pd
import sys
root=Path('tmp');root.mkdir(exist_ok=True)
R=pd.read_csv('tables/models.csv').set_index(['hip','group','model'])
F=pd.read_csv('tables/RV_predictions.csv').set_index(['model','epoch'])
S=pd.read_csv('tables/conditional_positions.csv').set_index(['group','model','epoch'])
def r(h,k='single',g=None):
 if g is None:g='calibrated' if h in (62350,70253) else 'chains'
 return R.loc[(h,g,k)]
def interval(a,field,nd=1):
 def fmt(i):return f'{a[field+str(i)]:.{nd}f}'.replace('-','−')
 return f'{fmt(50)} [{fmt(16)}, {fmt(84)}]'
def f(x):return f'{x:.2f}'.replace('-','−')
def tab(cols,body,kind=''):
 return '<table class="'+kind+'"><thead><tr>'+''.join('<th>'+str(a)+'</th>' for a in cols)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+str(a)+'</td>' for a in row)+'</tr>' for row in body)+'</tbody></table>'
titles=[];pages=[]
def page(tag,title,body):
 k=len(titles)+1;titles.append(title)
 pages.append(f"""<section><header><b>GAIA DR4　 /　 HipDR4</b><span>优先源复核　 •　 {tag}</span><strong>2026.12.23</strong></header><h1>{title}</h1>{body}<footer><b>Hipparcos IAD　 ×　 Gaia DR4　 ×　 视向速度</b><span>五源研究　 /　 J2017.5</span><strong>{k:02d}　 /　 09</strong></footer></section>""")
css=Path('../report.py').read_text().split('css="""')[1].split('"""')[0]+"""
 p{margin:7px 0 10px} .left td:last-child{padding-left:10px} td,th{white-space:nowrap}
 h1{font-size:26px} .sub{line-height:1.55} .two{display:flex;gap:19px;align-items:center}
 .two div{flex:1} .two img{width:49%;height:auto} .two p{font-size:13px}
 .lead{line-height:1.65} .small{font-size:12.25px} .eyebrow{font-size:12px;color:#17726c}
 .note{font-size:12px} .stats .stat strong{font-size:26px} .short{font-size:13.3px}
"""
url='https://github.com/phillippro/Gaia-DR4/tree/main/rv-accelerations/HipDR4/five'
keys=[62350,46754,72933,89558,70253]
a=r(62350)
status=['优先用同一仪器补测 RV','两个周期峰均保留','须检查双线和混光','长周期尾部明显','先鉴别近邻点源']
rows=[[h,interval(r(h),'P',2 if h==62350 else 1),interval(r(h),'mass',2 if h==62350 else 1),f'{r(h).p5_50*100:.0f}%',s] for h,s in zip(keys,status)]
page('结果总览','五个加速度源中，哪一颗最像冷巨行星？',f"""
<p class="lead"><b>HIP 62350 最值得优先测量。</b> 在单个暗伴星模型下，轨道周期约 7.6 年，质量约 8.5 倍木星质量，轨道半长轴约 4 au。现有数据尚不足以确认新的冷巨行星或褐矮星。</p>
<div class="stats"><div class="stat"><strong>5 颗</strong><span>逐源比较四类轨道模型</span></div><div class="stat"><strong>9 条</strong><span>新增高精度历史 RV</span></div><div class="stat"><strong>1 个历元</strong><span>HIP 70253 有近邻点源</span></div></div>
<h2>先用相同的低质量比模型比较五颗星</h2>
{tab(['HIP','周期（年）','质量（木星质量）','5–50 年','复核重点'],rows,'tight left')}
<p class="note">中位数及 16–84 百分位。第四列为该模型内周期落在 5–50 年的概率。采用 3–100 年的对数均匀周期先验、质量比 q &lt; 0.1，允许质量跨越 80 倍木星质量。此表未加入成像位置，也没有对不同模型作平均。</p>
<h2>数据改变了哪些判断</h2>
<p><b>HIP 62350</b>　把历史仪器零点与同色标准星联系起来，7.33 年附近的解明显优于 5.81 年附近的解。让各阶段零点独立后，差距大幅缩小。两颗暗伴星也能解释观测。</p>
<p><b>HIP 46754</b>　约 10 年和约 19 年两个分支的质量相差约 23 倍木星质量，现有证据积分对初始粒子敏感。这颗星值得作为褐矮星候选继续观测。</p>
<p><b>HIP 70253</b>　Keck 的 L′ 图像显示距主星约 0.75″ 的点源。若两者同距且点源导致天测加速度，轨道倾向更长周期，伴星也更可能具有恒星质量。需第二历元确认相对运动。</p>
<div class="box"><b>建议优先安排两项观测</b>　2027 年春季开始对 HIP 62350 做同仪器速度测量，2027 年 2 月前后为 HIP 70253 补拍高分辨率图像。两者均有可直接检验的预报，见第 4、8 页。</div>
<p class="small">这五颗星在此前的 NSS 标准轨道表和 OpenOrbit 比对中均无匹配轨道。星表缺项不能单独证明新发现。第 10 页起原样保留此前的样本筛选与全天匹配报告。五颗星的最新判断以本篇为准。<a href="{url}">查看代码和后验样本</a></p>""")
obs=pd.read_csv('../results/priority_rv.csv').set_index('hip')
archive=pd.read_csv('rvsearch/extra_rv.csv')
page('观测依据','档案中新增了哪些可用观测？',f"""
<p class="lead">逐星核对编号、指向与自行后，两颗星有可加入似然的历史速度。另有五帧 HIRES 原始光谱和两帧 OSIRIS 积分视场光谱，仍需专门归约。</p>
{tab(['HIP','Hip IAD','Gaia 沿扫','原有 RV','新增 RV','与轨道检验相关的档案'],[[h,int(obs.loc[h].nh),int(obs.loc[h].ng),int(obs.loc[h].nr),int(sum(archive.hip==h)),t] for h,t in zip(keys,['OSIRIS 两帧，未取得整流矩阵','APOGEE 已计入原样本','未取得近邻高分辨率约束','未取得近邻高分辨率约束','NIRC2 单历元，HIRES 五帧'])],'left tight')}
<p class="note">沿扫数据按归算后的 Gaia 过境计数。原有 RV 包括 Gaia 逐历元数据及筛选后的 LAMOST、APOGEE 数据。新增速度均来自 Soubiran 等（2018）的逐次测量表，未重复加入该表的均值。</p>
<h2>新增的 ELODIE 和 SOPHIE 速度</h2>
{tab(['HIP','仪器阶段','JD','RV（km/s）','形式误差（m/s）','光谱编号'],[[i.hip,('ELODIE' if i.inst=='ELODIE' else 'SOPHIE' if i.jd<2455730 else 'SOPHIE+'),i.jd,f'{i.rv:.3f}'.replace('-','−'),f'{i.err*1000:.1f}',i.idspec] for i in archive.itertuples()],'tight')}
<p class="note">上表为原刊速度，日期为整日 JD。SOPHIE+ 表示 2011 年光纤改造后。拟合中处理了仪器零点、透视漂移和附加噪声。不同仪器原始读数之间的差不能直接解释为轨道速度变化。</p>
<h2>检索边界</h2>
<p class="short">检查了 VizieR 的 RV 巡天表、Keck、ESO、CADC、MAST 与 ESA HST 足迹，以及 WDS、INT4 和 ExoFOP。OHP 返回访问限制，DACE 服务不可用，Gemini 直接接口要求登录。没有匹配记录的目标仍可能有其他档案。</p>
<p class="short">HIP 62350 的两帧 OSIRIS Kn3 光谱拍于 2008 年 5 月 15 日。缺少归约立方体和相应整流标定，无法给出对比度上限。HIP 70253 的 HIRES 观测包含四次碘池曝光和一帧模板，尚未提取精密速度。</p>
<p class="small"><a href="https://doi.org/10.26093/cds/vizier.36160007">VizieR J/A+A/616/A7</a>　·　<a href="{url}/rvsearch">速度检索和标定记录</a>　·　<a href="{url}/imaging">成像查询和逐帧记录</a></p>""")
rows3=[[label,interval(a,field,nd)] for label,field,nd in [('P（年）','P',2),('质量（木星质量）','mass',2),('偏心率 e','e',2),('倾角 i（度）','i',1),('半振幅 K（m/s）','K',1),('光心半长轴（mas）','a0',3)]]
page('HIP 62350　 /　 HD 111069','约 4 au 处的行星质量解',f"""
<p class="lead">72 条 Hipparcos IAD 与 69 次 Gaia 沿扫观测共同约束天测轨迹。原有 25 条 Gaia RV 和 1 条 LAMOST RV 对几十米每秒的速度振幅约束有限。新增五个历元主要改变周期和轨道方向的后验分布。</p>
<img class="chart" src="tmp/density.png">
<p class="note">图 1　暗伴星模型的边缘后验。橙线允许三个仪器阶段使用独立零点，绿线加入标准星零点约束。为便于阅读，图中仅显示主要区间。13 倍木星质量是本报告的操作性分界。</p>
<h2>有标准星校准时的单伴星后验</h2>
{tab(['物理量','中位数 [16%, 84%]','物理量','中位数 [16%, 84%]'],[rows3[i]+rows3[i+3] for i in range(3)])}
<p>相对轨道半长轴 3.97 [3.79, 4.19] au，边缘视差 15.278 [15.263, 15.293] mas。最接近参考历元的近星点时刻为 2019.26 [2018.96, 2019.50]。后验中有 {100*a.p_planet:.2f}% 的伴星质量低于 13 倍木星质量。这一比例仅适用于该模型及其先验。</p>
<p>按主星绕质心的运动定义轨道方向，J2017.5 平近点角为 276° [264°, 294°]，升交点经度为 14° [−19°, 68°]，近星点幅角约为 1° [−64°, 35°]。角度已跨 360° 展开。角参数有强相关性，计算星历应使用联合样本。</p>
<div class="box warn"><b>为何仍列为候选</b>　加入第二颗暗伴星后，对数证据仅降低 {f(a.logZ-r(62350,'double').logZ)}。双伴星模型中有 84% 的样本至少有一个周期落在 6.5–9 年，信号可由内轨或外轨承担。第二个周期未得到唯一约束。</div>
<p class="small">单独用亮度和颜色检验，单星光对近等质量双星的证据比约为 12∶1。放宽主序散布后降至约 2.5∶1。DR3 有重复源标记，仍需检查高分辨率光谱的线形与混光。</p>""")
def delta(g):return r(62350,'w0',g).logZ-r(62350,'w1',g).logZ
def pred(k,t):return interval(F.loc[(k,t)],'delta_ms',1)
page('HIP 62350　 /　 独立检验','一条 ELODIE 速度改变了多少判断？',f"""
<p>按同色标准星校准后，2004 年 ELODIE 相对 2009 年三次 SOPHIE 均值约高 150 m/s，跨仪器散布约为 44 m/s。2017 年的 SOPHIE+ 相对 2009 年约高 19 m/s，低于约 25 m/s 的跨阶段散布。</p>
<h2>以原有天测和 RV 拟合，再预测新增速度</h2>
{tab(['新增数据或处理方式','预测 ln B','周期 16–84%（年）','两周期窗 Δln Z'],[[n,ln,interval(r(62350,'single',g),'P',2),d] for n,ln,g,d in [('标准星校准，噪声底 6 m/s','+3.31','calibrated',f(delta('windows'))),('校准，噪声底 10 m/s','+3.07','chains_jitter',f(delta('windows_jitter'))),('仅 SOPHIE 两阶段校准','−0.23','chains_sophie','—'),('三个阶段独立零点','−0.02','chains_free',f(delta('freewin')))]],'tight')}
<p class="note">预测 ln B 只比较新增 RV 在轨道预报与恒速模型下的概率。最后一列另行比较以 7.33 年、5.81 年为中心的两个等宽对数周期窗，正数支持前者。标准校准和独立零点均直接采样，10 m/s 行用重要性重加权。窗口由原拟合指定，不能解释成盲搜显著性。</p>
<h2>用同一套光谱仪直接检验轨道方向</h2>
<img class="chart" src="tmp/forecast.png">
<p class="note">图 2　以 2027.25 为速度零点。实线为分窗后验中位数，阴影为 68% 区间。单位 m/s，已扣除透视漂移，未加入新测量噪声。</p>
{tab(['观测季','7.33 年分支（m/s）','5.81 年分支（m/s）','全周期单伴星（m/s）'],[[t,pred('w0',t),pred('w1',t),pred('single',t)] for t in [2027.5,2028.25,2029.25]],'tight')}
<div class="box"><b>观测建议</b>　2027 年 3–5 月取 3–4 个分散夜的基线，6 月再测，2028 年春复测至少 3 夜。争取单夜精度不差于 5 m/s，同步保存活动指标、线平分线和双峰检验。若速度持续上升，应重新比较短周期分支和双伴星模型。</div>""")
robust=pd.read_csv('tables/hip62350_robust.csv')
names=['基准校准','全星等统一参考架','参考架先验宽度加倍','Hip 单点附加 2.16 mas','Gaia 误差放大 20%','仅关闭天测透视项']
omit=r(62350,'single','omit')
page('HIP 62350　 /　 天测稳健性','最后一次 Gaia 过境有多大影响？',f"""
<p class="lead">对 69 次 Gaia 过境和 72 条 Hipparcos 观测逐一做留一检验。单暗伴星的质量中位数在 7.60–8.77 倍木星质量之间，影响最大的是最后一次 Gaia 过境。</p>
<img src="tmp/scans.png" class="chart">
<p class="note">图 3　蓝点为减去无轨道模型后、按单点误差归一化的沿扫残差。橙色为加入轨道后拟合轨迹的变化及 68% 区间，包括同步调整视差和自行的影响。每次扫描投影不同，不能把图中各点连成二维天球轨迹。</p>
<h2>对影响最大的过境重新独立积分</h2>
<p>该点的归一化残差从 +9.29 降至 +0.60。用杠杆值更新残差、行列式和自由度后，该点的留一权重有效样本数最低，约为 277。因此单独剔除该点，再做三次完整拟合。</p>
<div class="box"><b>去掉 2019.969 年的过境</b>　周期变为 {interval(omit,'P',2)} 年，质量变为 {interval(omit,'mass',2)} 倍木星质量。区间有所展宽，但低质量伴星解仍然存在。这一检验不能排除多个过境共享的标定偏差。</div>
<h2>改变参考架和误差模型</h2>
{tab(['设置','周期（年）','质量（木星质量）','权重有效样本数'],[[n,interval(d,'P',2),interval(d,'mass',2),f'{d.IS_N:.0f}'] for n,(_,d) in zip(names,robust.iterrows())],'tight')}
<p class="small">这些设置沿用相同的历史速度校准。表中有效样本数只反映重要性权重的集中程度。双伴星的相对证据对计算路径更敏感，直接积分给出 −1.31，从原始轨道样本重加权给出 +0.03，无法据此确定伴星数目。</p>""")
kinds=['single','stellar','twin','double']
rows=[]
for h in keys:
 rr=[r(h,k) for k in kinds]
 rows.append([h]+[f(t.logZ-rr[0].logZ) for t in rr]+[f(max(t.logZ_sd for t in rr))])
wide=r(89558,'single','extended');other=r(89558,'stellar','extended')
page('模型比较','哪些系统仍有褐矮星解？',f"""
<p class="lead">对每个目标分别积分四种模型。下表把单个低质量比暗伴星设为零。正值支持该列模型，负值支持基准模型。应同时检查不同随机种子间的波动和周期先验。</p>
{tab(['HIP','单暗伴星','发光伴星','近等质量双星','双暗伴星','最大 σ(ln Z)'],rows)}
<p class="note">各列为相对对数证据 Δln Z，最后一列是四种模型中最大的三次 ln Z 样本标准差。各目标均用 3–100 年外轨周期先验，HIP 62350、70253 含校准后的历史 RV。此处未假定 HIP 70253 的近邻与主星相伴。Δln Z 不能直接换算成天体分类概率。</p>
<h2>HIP 46754　两个可重复搜索的周期区间</h2>
{tab(['分窗中心','后验周期（年）','质量（木星质量）','分窗 ln Z','重复 σ'],[[s,interval(t,'P'),interval(t,'mass'),f(t.logZ),f(t.logZ_sd)] for s,t in [('10.39 年',r(46754,'w0','windows')),('18.82 年',r(46754,'w1','windows'))]],'tight')}
<p>长周期窗积分较高，但两窗的差值与重复运行的起伏相近。全域单暗伴星的三次 ln Z 极差为 {f(r(46754).logZ_range)}。短周期窗允许质量接近氢燃烧边界，发光伴星模型的中位质量约为 {r(46754,'stellar').mass50:.0f} 倍木星质量。优先用同一仪器测量速度斜率及曲率，切勿把跨峰中位数作为星历。</p>
<h2>HIP 72933　先复核光谱是否混合</h2>
<p>单暗伴星的质量为 {interval(r(72933),'mass')} 倍木星质量，发光伴星模型则为 {interval(r(72933,'stellar'),'mass',0)} 倍木星质量。两类模型均有支持。DR3 的双星分类分值接近 1，DR4 有 6/35 次速度经过解混。该分值只用作警示，尚无双线确认。建议先比较双模板互相关和跨历元线形。</p>
<h2>HIP 89558　周期后验随先验上限移动</h2>
<p>原试解约 31 年。把周期上限从 100 年放宽到 500 年后，单暗伴星的周期变为 {interval(wide,'P',0)} 年，仅 {100*wide.p5_50:.0f}% 落在 5–50 年。发光伴星模型给出 {interval(other,'P',0)} 年，与低质量比模型的 Δln Z 为 {f(other.logZ-wide.logZ)}。长期速度加速度和成像比进一步收窄周期先验更有价值。</p>
<div class="box">这三颗星均未新增可直接使用的高精度 RV。HIP 46754 可优先作为褐矮星候选复测，另两颗的恒星质量分支需要保留。</div>""")
page('HIP 70253　 /　 Keck NIRC2','0.75 角秒处的近邻是否真实？',f"""
<p class="lead">2022 年 2 月 12 日，Keck/NIRC2 的五张 27 秒长曝光在主星以南均显示一个近似点源。五张图像只提供一个历元，观测期间场旋约 1.24°。</p>
<div class="two"><img src="imaging/nirc2.png"><div>
<h2>L′ 波段单历元读数</h2>
{tab(['量','五帧均值','帧间标准差'],[['角距','747.7 mas','3.4 mas'],['方位角','174.72°','0.89°'],['ΔL′','5.23 mag','0.032 mag']],'tight')}
<p>以离轴短曝光为流量参考，以涡旋热背景估计星心，采用 9.971 mas/像素。点源与参考星像的半高宽分别约为 7.1 和 7.2 像素。</p>
<p>星心误差、畸变和通量损失尚未外标定。联合检验暂取 30 mas、3° 和 0.4 mag 作为系统误差尺度。不能从帧间重复性直接推断发现显著性。</p></div></div>
<p class="note">图 4　Keck 2022A_U187，L′ 涡旋日冕仪图像。十字为估计中心，圆圈为待验证点源。依探测器方向显示，北向下、东向右。原帧标识与测量过程见成像目录。</p>
<h2>把静止背景源推回 1999 年</h2>
<p>若点源在远处且位置固定，按主星自行和视差传播，在 1999 年 3 月的 2MASS 图像中应距主星约 6.1″。该位置的 J、H、Ks 残差分别为同半径背景稳健散布的 +0.28、+0.58、−0.23 倍，未见明显峰值。</p>
{tab(['注入 Ks 星等','12.0','12.5','13.0'],[['响应超过 5 倍稳健散布','57 / 57','48 / 57','8 / 57']],'tight')}
<p class="small">在同半径 19 个方位使用 3 个局部模板，比较已知位置的响应。模板和背景并不独立。该测试削弱了较亮的静止背景星解释，无法排除更红、更暗、有自行的投影源或仪器残斑。</p>
<div class="box warn">2001 年的可见光散斑观测未分辨双星，档案缺少随角距变化的对比度曲线。要检验共同自行，需要在同一波段复拍，并用第二个波段约束颜色。</div>""")
q=r(70253,'stellar','imagefit')
def imgrow(k,name):
 t=r(70253,k,'imagefit')
 return [name,interval(t,'P',0),interval(t,'mass',0),f(t.logZ-q.logZ),f(t.logZ_sd)]
def skyrow(k,label):
 t=S.loc[('imagefit',k,2027.116)]
 return [label,interval(t,'rho',0),interval(t,'PA',1)]
page('HIP 70253　 /　 物理关联检验','如果近邻就是加速度的来源',f"""
<p class="lead">观测角距在主星距离上对应约 31.2 au。假定总质量为 1 个太阳质量，束缚椭圆轨道必须满足 r &lt; 2a，因此周期下限约 62 年。原来约 37 年的低质量伴星无法同时解释这个角距。</p>
<h2>用点源位置重新采样，不把物理关联当作结论</h2>
{tab(['条件模型','外轨周期（年）','外伴星质量（木星质量）','Δln Z','重复 σ'],[imgrow(k,n) for k,n in [('single','单暗伴星'),('stellar','发光伴星'),('twin','近等质量双星'),('mixed','发光外伴星＋暗内伴星')]],'tight')}
<p class="note">采用 3–500 年外轨周期先验。四个模型均假定点源为外伴星，使用相同位置似然，Δln Z 相对发光伴星模型。未估计与背景源的关联赔率。ΔL′ 独立检查，未作为位置似然的一部分。</p>
<p>发光伴星的证据高于低质量比模型。这里的单暗伴星解也超过了 80 倍木星质量，忽略其光度只能用来检验极限情形。加入暗内伴星后 Δln Z 为 {f(r(70253,'mixed','imagefit').logZ-q.logZ)}，内轨周期 {interval(r(70253,'mixed','imagefit'),'inner_P')} 年。没有足够证据要求第二个伴星。将位置误差加倍后重加权，发光单伴星分支的质量中值为 {r(70253,'stellar','imagefit_image2').mass50:.0f} 倍木星质量，权重有效样本数约 {r(70253,'stellar','imagefit_image2').IS_N:.0f}。</p>
<h2>光度与动力学质量存在差异</h2>
<p>若为同距场矮星，由 ΔL′、合光 Ks 及经验颜色估算的质量为 0.110 [0.096, 0.130] 倍太阳质量，BHAC15 估算约 0.108 倍。发光单伴星的动力学质量为 {q.mass50/1047.3486:.3f} [{q.mass16/1047.3486:.3f}, {q.mass84/1047.3486:.3f}] 倍太阳质量。尚无直接 ΔKs 测量，主星偏贫金属，光度转换、质心位置和伴星多重性均需核实。</p>
<h2>2027 年 2 月的相对位置预报</h2>
{tab(['假设','角距（mas）','从北向东的方位角（度）'],[skyrow('stellar','发光单伴星'),skyrow('mixed','发光外伴星＋暗内伴星'),['远处固定背景源','1,979','141.4']],'tight')}
<div class="box"><b>建议覆盖至少 2.5″ 半径。</b> 用 L′ 重复原测量，配合 Ks 或 H 测色，取得非饱和星心和畸变定标。即使相对位置符合共同自行，也须检验该点源能否同时解释加速度、速度变化和光度。</div>
<p class="small">方位角与角距均为相对主星的预报。背景轨迹忽略背景源自身的视差与自行。<a href="{url}/stellar">颜色假设、演化模型和背景轨迹</a></p>""")
page('推断与复现','如何复核这些结果',f"""
<h2>观测方程与噪声</h2>
<p>继承前期逐过境沿扫数据及 Hipparcos IAD，统一到 J2017.5 切平面。按星等组改正参考架定向、自旋和视差差异，加入一阶透视加速度与速度的长期漂移。Hipparcos 帧残差的位置和自行先验尺度分别为 1 mas 和 0.22 mas/年，单点误差另加 0.6 mas。未重复使用 NSS 加速度或轨道参数作为独立测量。</p>
<p>轨道位移以 au 表示，连同视差因子进入同一列，再积分视差、位置、自行、仪器零点及模板等线性参数，保留随轨道变化的行列式。天测与原有 RV 各引入一个方差乘子，取逆伽马分布，形状和尺度均为 12.5。角距条件使用每个轨道样本的条件视差估计，第 3 页的边缘视差另积分了条件分布。</p>
<h2>物理模型与先验</h2>
{tab(['模型','质量比 q','光度与动力学假设'],[['单暗伴星','0.0003–0.1','忽略伴星光，RV 振幅由质量和倾角决定'],['发光伴星','0.1–0.8','合成 G 光心，红端混光至单线速度间插值'],['近等质量双星','0.8–1','相同光心与混光处理，q 取均匀分布'],['双暗伴星或混合模型','内轨 0.0003–0.06','两条开普勒轨道，限制径向范围不交叉']],'tight left')}
<p class="short">其余 q 与周期均取对数均匀先验，主星质量以FLAME 的 XP 或 RVS 估计为中心，ln M 的标准差为 0.10，截断在 ±3σ。轨道取向各向同性，角变量均匀。外轨 e 在 0–0.93 内均匀，内轨 e 上限 0.85，内轨周期介于 0.5 年和外轨的三分之一。双伴星外轨偏心率另受不交叉条件限制，未检验长期 N 体稳定性。</p>
<p class="short">按观测颜色插值主序光度关系，绝对 G 星等散布下限为 0.25 mag。混光参数在红端流量加权与主星速度之间均匀分布，无法覆盖所有双线测量偏差。额外的颜色星等检验只作对照。没有显式拟合恒星活动相关噪声。</p>
<h2>历史速度标定与数值检查</h2>
<p class="short">剔除目标后，使用 B−V 为 0.55–0.75 的共同标准星。SOPHIE+ 减 SOPHIE 为 +8 ± 25.2 m/s（417 颗），ELODIE 相对 SOPHIE 为 −58 ± 43.7 m/s（473 颗），相对 SOPHIE+ 为 −62 ± 47.4 m/s（501 颗）。散布取 1.4826 MAD，每个目标只用相对一个参照仪器的零点差。</p>
<p class="short">共 44 组直接积分，每组 3 个独立种子，共 132 次退火序贯蒙特卡洛计算，每次 1,500–2,400 个粒子。每一步目标有效比例 70%，证据在线性空间平均。重复波动只衡量计算稳定性，未计入模型系统误差。结果未校正从母样本挑选这五颗星的选择效应。</p>
<p class="small"><a href="{url}">复现入口与样本</a>　·　<a href="{url}/tables">证据和预测表</a>　·　<a href="https://arxiv.org/abs/1804.09370">Soubiran 等 2018</a>　·　<a href="https://koa.ipac.caltech.edu/">Keck Observatory Archive</a>　·　<a href="https://doi.org/10.3847/1538-4357/aaf3bc">Mann 等 2019</a></p>
<p class="note">附录沿用此前报告原页码。第 10 页为 10,307 源联合拟合，第 19 页为全天母样本交叉匹配。</p>""")
html='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>五个加速度源的贝叶斯轨道复核</title><style>'+css+'</style><body>'+''.join(pages)+'</body></html>'
(root/'five.html').write_text(html)
pdf=HTML(string=html,base_url=str(Path.cwd())).render()
assert len(pdf.pages)==9, len(pdf.pages)
for j,p in enumerate(pdf.pages):
 box=next(b for b in p._page_box.descendants() if getattr(b,'element_tag',None)=='section')
 footer=next(b.position_y for b in box.children if b.element_tag=='footer')
 bottom=max(b.position_y+b.margin_height() for b in box.children if b.element_tag!='footer')
 print(j+1,'clearance px',round(footer-bottom))
doc=fitz.open(stream=pdf.write_pdf(),filetype='pdf')
base=Path(sys.argv[1]) if len(sys.argv)>1 else Path('../Gaia_DR4_Acceleration_CN.pdf')
with fitz.open(base) as old:
 assert len(old) in (14,23,30)
 doc.insert_pdf(old,from_page=len(old)-14)
doc.set_toc([[1,t,k+1] for k,t in enumerate(titles)]+[[1,'附录一　10,307 颗星的联合拟合与筛选',10],[1,'附录二　全天加速度源交叉匹配',19]])
doc.set_metadata({'title':'Gaia DR4 加速度源 | 五个优先目标的贝叶斯联合拟合与存档观测','subject':'Hipparcos IAD、Gaia DR4、RV 与 Keck 成像 · 2026-12-23'})
doc.save(root/'Gaia_DR4_Acceleration_CN.pdf',garbage=4,deflate=True)
for k in range(9):
 doc[k].get_pixmap(matrix=fitz.Matrix(.95,.95)).save(root/f'page{k+1}.png')
