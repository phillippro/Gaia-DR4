"""Seven-page follow-up. Append the previous 23 pages in their original order."""
from pathlib import Path
from weasyprint import HTML
import pandas as pd, numpy as np,fitz,sys
root=Path("tmp");root.mkdir(exist_ok=True)
def read(f):return pd.read_csv('tables/'+f+'.csv')
R=read('fits').set_index(['data','model'])
V=read('validation')
L=read('fixed_period')
P=read('trend')
D=read('hybrid_dates')
H=read('hybrid_trend')
old=pd.read_csv('../tables/models.csv').set_index(['hip','group','model'])
repo='https://github.com/phillippro/Gaia-DR4/tree/main/rv-accelerations/HipDR4/five/hip62350'
def num(x,f=1):return f'{x:z.{f}f}'.replace('-','−')
def iv(r,key,d=2):return num(r[key+'50'],d)+' ['+num(r[key+'16'],d)+', '+num(r[key+'84'],d)+']'
def pct(x):return num(x*100)+'%'
def rvrow(n,s=3,scheme='span',red=0,df=V,jitter=3):
 x=df[(df.scheme==scheme)&(df.n==n)&(df.instr==s)&(df.jitter==jitter)&(df.red==red)].set_index('truth')
 assert len(x)==3
 return [x.loc[k] for k in ['w7','w5','double']]
def rates(n,s=3,scheme='span',red=0,df=V,jitter=3):
 return [pct(x.correct) for x in rvrow(n,s,scheme,red,df,jitter)]
def tab(columns,rows,c='tight'):
 return '<table class="'+c+'"><thead><tr>'+''.join(f'<th>{v}</th>' for v in columns)+'</tr></thead><tbody>'+''.join('<tr>'+''.join(f'<td>{v}</td>' for v in row)+'</tr>' for row in rows)+'</tbody></table>'
pages=[];titles=[]
def page(tag,title,body):
 titles.append(title);j=len(titles)
 pages.append(f"""<section><header><b>GAIA DR4　 /　 HIP 62350</b><span>HD 111069　 •　 {tag}</span><strong>2026.12.23</strong></header><h1>{title}</h1>{body}<footer><b>HipDR4　 /　 天测独立检验与 RV 观测设计</b><span>2027 – 2028</span><strong>{j:02d}　 /　 07</strong></footer></section>""")
css=Path('../../report.py').read_text().split('css="""')[1].split('"""')[0]+"""
td,th{white-space:nowrap} .note{font-size:12.2px} .short{font-size:13.2px} .stat strong{font-size:25.5px} table.tight td,table.tight th{padding:5px 5px} section:nth-child(5) .chart{width:94%} section:nth-child(6) table.tight td,section:nth-child(6) table.tight th{padding:4.4px 5px} .stats .stat{padding:11px 10px} .stats .stat span{font-size:11.9px}
"""
a=R.loc[('sky','free')];b=R.loc[('noE','single')];d=R.loc[('sky','single')]
def mainrow(label,r):return [label,iv(r,'P'),iv(r,'mass'),iv(r,'K',0)]
page('核心结论','不用任何 RV，能否恢复 HIP 62350 的行星？',f"""
<p class="lead"><b>天测独立恢复了约 7.6 年的轨道信号。</b> 如果光心运动来自一颗暗伴星，推得的质量约为 8 倍木星质量。仅凭现有天测，仍无法唯一确定周期、伴星数目或发光伴星的贡献。</p>
<div class="stats"><div class="stat"><strong>7.58 年</strong><span>仅天测的周期中位数</span></div><div class="stat"><strong>0.432 mas</strong><span>光心轨道半长轴中位数</span></div><div class="stat"><strong>7.96 M<sub>J</sub></strong><span>单暗伴星假设下的质量</span></div></div>
<h2>从完全不使用速度到保留其余速度</h2>
{tab(['拟合输入及先验','周期（年）','质量（木星质量）','K（m/s）'],[mainrow('仅天测，光心尺度自由',a),mainrow('仅天测，单暗伴星',d),mainrow('天测＋其余 30 条 RV',b),mainrow('前版，含 ELODIE',old.loc[(62350,'calibrated','single')])])}
<p class="note">中位数及 16–84 百分位。前两行完全去掉速度数据，K 为暗伴星解释下的预报。首行轨道先验直接作用于光心尺度，拟合后才换算质量。最后一行仅引用前版结果作比较，2004 年 ELODIE 速度未进入本轮新拟合或模拟。</p>
<h2>两个观测问题需要分别回答</h2>
<p><b>能否测出显著速度变化？</b>　如果 7.33 年附近分支为真，每夜仪器误差 3 m/s，另有 3 m/s 独立抖动，从剔除 ELODIE 后的联合后验出发，在两年首尾密集观测时，检出 3σ 速度趋势的平均概率在 7 夜首次超过 90%。这个最小值取决于分支和排期。</p>
<p><b>能否判定是哪条轨道？</b>　本次没有找到能可靠区分两个周期分支与双伴星的最低夜数。主网格从 2 夜到 96 夜，另测了两年全部 336 个候选夜的极端情形。在 96 夜分散覆盖可见时段、仪器误差 3 m/s 并加 3 m/s 抖动时，三类真值的强证据正确判别率分别约为 17%、29% 和 56%。双伴星的这一估计受有效模板数限制。</p>
<div class="box"><b>建议先申请 12 个独立夜，分两年执行。</b>　两端各留 3 夜，其余 6 夜测量曲率。在上述白噪声条件下，7.33 年分支的趋势检出率约为 91%。同时保留对双线、混光和活动的光谱检验。第 6 页列出冷湖的示例时刻。</div>
<p class="small">本次分析使用 Gaia DR4 源 3927604694336986368。第 8 页起为项目仓库保存的前两阶段分析及原始交叉匹配，保留各阶段原页码。<a href="{repo}">复算说明、样本与观测表</a></p>""")
page('天测信息量','轨道弯曲清晰，周期仍有多个峰',f"""
<p>从 72 条 Hipparcos IAD 和 69 次 Gaia DR4 沿扫过境重新构建设计矩阵。没有使用测得的系统 RV 来修正透视加速度，也没有把 NSS 的加速度解再次加入似然。主拟合对周期采用 3–100 年对数均匀先验，允许光心轨道的物理尺度独立变化。</p>
<img class="chart" src="tmp/period.png">
<p class="note">图 1　虚线标出前版的 5.81、7.33 年试解。深蓝色为自由光心模型，绿色为保留其余 RV 的单暗伴星模型。右图假定伴星在可见光中可忽略。曲线在分箱后平滑，仅展示主要区间。</p>
<h2>改变先验和透视处理后，主峰保留</h2>
{tab(['纯天测检验','周期（年）','偏心率','倾角（度）'],[[label,iv(t,'P'),iv(t,'e'),iv(t,'i',1)] for label,t in [('基准，3–100 年',a),('扩大至 0.5–500 年',R.loc[('sky','wide')]),('把系统速度固定为零',R.loc[('zero','free')])]])}
<p>基准模型中，光心半长轴为 {iv(a,'a0',3)} mas。约 {pct(a.w7)} 的周期样本落在 7.33 年附近，{pct(a.w5)} 落在 5.81 年附近，其余 {pct(1-a.w7-a.w5)} 在两窗以外。全域 95% 周期区间为 {a.P2:.2f}–{a.P98:.2f} 年。不能把中位数解释为唯一周期。</p>
<h2>与非周期弯曲比较</h2>
<p>以无轨道的天测模型为基准，自由开普勒轨道的 ln B 为 +98.0。对两套天测统一加三阶运动项得到 +44.1，只在 Gaia 时段加四阶运动项得到 +76.2。后一个灵活模型仍落后约 21.8 个对数单位。</p>
<div class="box warn">多项式检验给每阶每个方向的导数 0.3 mas/年ᵏ 的高斯先验尺度。它只检验一种平滑系统偏差。参考架、扫描角相关残差和跨过境相关噪声仍会影响实际置信度。</div>
<p class="small">质量换算使用 FLAME XP 主星质量 1.069 倍太阳质量及 10% 的对数散布。该假设下的相对轨道半长轴为 {iv(a,'a_AU')} au。<a href="{repo}/blob_placeholder">非周期模型检验表</a></p>""".replace(repo+'/blob_placeholder',repo.replace('/tree/','/blob/')+'/comparison.csv'))
page('周期与伴星数目','去掉 ELODIE 后，速度方向也变得不确定',f"""
<p class="lead">分别在前版两个周期峰附近重新积分。对仅天测的单暗伴星模型，7.33 年窗相对 5.81 年窗的证据比约为 4∶1。加入其余 30 条速度后约为 7.5∶1。</p>
{tab(['输入','7.33 年窗后验（年）','5.81 年窗后验（年）','Δln Z'],[['仅天测',iv(R.loc[('sky','w7')],'P'),iv(R.loc[('sky','w5')],'P'),'1.39'],['保留非 ELODIE 速度',iv(R.loc[('noE','w7')],'P'),iv(R.loc[('noE','w5')],'P'),'2.02'],['含 ELODIE 的前版','7.51 [7.29, 7.75]','6.02 [5.79, 6.22]','5.25']])}
<p class="note">两个周期窗均取 |ln(P/P₀)| &lt; 0.08。非 ELODIE 行列出初始四次积分的分位数，证据差按各 12 次积分合并。窗口由既有解指定，不能代表全域搜索的发现显著性。</p>
<img src="tmp/rv.png" class="chart">
<p class="note">图 2　相对 2027.0 的速度变化。阴影为 16–84 百分位。左图显式纳入升交点的两个对称解，两条中位线在零处重合。右图保留 25 条 Gaia、1 条 LAMOST 和 4 条 SOPHIE 速度。图中未加入未来观测噪声。</p>
<h2>仅靠光心不能排除近等质量双星</h2>
<p>纯天测给定主星质量先验、按各模型选取质量比先验时，单暗伴星的对数证据比近等质量双星高 1.63，比双暗伴星高 0.75。近等质量双星可在 q 约 0.993 时让质量中心与光心接近，产生相似的低振幅天测轨迹。此处没有加入颜色星等打分。</p>
<p>去掉 ELODIE 但保留其余 RV 后，单暗伴星相对双暗伴星的 Δln Z 约为 0.91。双伴星模型允许约 7 年的信号来自内轨或外轨。较弱分量在两年内的速度极差有 33% 的概率低于 5 m/s，容易被观测噪声掩盖。</p>
<div class="box">因此，前版“两个周期预报的速度变化方向相反”只能描述特定校准和后验中位数。新速度若显示上升或下降，仍需用完整轨道样本比较似然。</div>""")
def classrow(n):
 rr=rvrow(n)
 return [n]+[pct(t.correct) for t in rr]+[pct(max(t.false_decisive for t in rr)),num(rr[-1].median_ESS,1)]
page('RV 注入恢复','2027–2028 年需要多少个独立观测夜？',f"""
<p class="lead">以剔除 ELODIE 后的天测和其余 30 条速度为起点，未找到能同时区分三种模型的最低夜数。每夜只计一个历元，叠加曝光可提高单夜精度。</p>
<p>本报告将可靠判别定义为，每种真实模型分别有至少 90% 的模拟观测能以贝叶斯因子 ≥10 同时胜过另两种解释，并且各模型被强证据误判的概率均不超过 5%。对三个备选假设取相同权重，只计算新 RV 增加的判别力。</p>
<img src="tmp/classify.png" class="chart">
<p class="note">图 3　每夜仪器误差与独立抖动均为 3 m/s，跨两年填补最长观测空档。虚线为 90% 目标。左图即使证据很接近也取第一名。右图允许结论为“尚不能区分”。</p>
<h2>新 RV 对三模型的强证据正确判别率</h2>
{tab(['夜数','7.33 年分支','5.81 年分支','双伴星','最高误判率','双伴星 ESS'],[classrow(n) for n in (4,6,12,24,48,96)])}
<p class="note">每格每类真值 2,048 次留出模拟。最高误判率为三类中最大的强证据误判率。最后一列是双伴星为真时，计算该模型预测似然的中位有效样本数。小于 10 时，具体百分比可能明显受模板稀疏影响。</p>
<div class="box warn"><b>看结果时应区分“排名第一”和“足以确认”。</b>　12 夜时，7.33 年分支为真，约 70% 的试验把它排在第一，但只有约 2% 能以 10∶1 同时胜过两个替代模型。双伴星经常能拟合近似相同的速度曲线。</div>
<p class="small">即使暂时移除双伴星，在 96 夜、仪器误差 3 m/s 时，仅比较两周期窗的强证据正确率也只有 {pct(rvrow(96)[0].pair_correct)} 和 {pct(rvrow(96)[1].pair_correct)}。增加观测时长可能比在同一季密集重复更有价值。</p>""")
def minimum(k,scheme,s):
 sub=P[(P.truth==k)&(P.scheme==scheme)&(P.instr==s)&(P.prob>=.9)]
 return str(int(sub.n.min())) if len(sub) else '未达到'
page('精度与采样','如果只要求检出速度趋势，门槛低得多',f"""
<p>事先指定线性斜率检验，对每条开普勒速度曲线在实际采样时刻拟合一条直线，计算含噪斜率的绝对值超过 3 倍标准误的概率，再按轨道后验加权。斜率显著不要求整条速度曲线呈线性。</p>
<img class="chart" src="tmp/trend.png">
<p class="note">图 4　以冷湖可用夜为例，从两年最早与最晚的候选夜开始，交替向内取点，每端隔一个可用夜。设仪器白噪声和额外白噪声均为 3 m/s。7.33 年分支在 6 夜为 89.8%，7 夜为 90.4%，两者非常接近。</p>
<h2>达到 90% 趋势检出率的第一个夜数</h2>
{tab(['单夜仪器误差','7.33 年，首尾','7.33 年，分散','5.81 年，首尾','双伴星，首尾'],[[f'{s} m/s',minimum('w7','edges',s),minimum('w7','span',s),minimum('w5','edges',s),minimum('double','edges',s)] for s in [1,3,5,10,20]])}
<p class="note">固定加入 3 m/s 的额外独立抖动。逐一计算 2–96 夜。表内“未达到”只指所测序列。门槛附近的一个夜次差异可能小于模型误差。分散采样依次填补可见时段中距离已有时刻最远的空档。</p>
<h2>不同仪器精度下，12 夜能区分几个模型？</h2>
{tab(['精度','7.33 年判对率','5.81 年判对率','双伴星判对率','三者均达标'],[[str(s)+' m/s']+rates(12,s)+['否'] for s in [1,3,5,10,20]])}
<p class="small">下表采用分散采样的三模型强证据标准。首尾采样有利于测量总变化量，中间时刻提供曲率信息。若目标是判别周期，建议优先保留中间历元。</p>""".replace('下表采用','第二张表采用'))
a7=D[D.model=='w7'].reset_index(drop=True);a5=D[D.model=='w5'].reset_index(drop=True)
def timepoint(r):return r.local[:16].replace('T',' ')
def datecell(r):return [timepoint(r),num(r.altitude,0)+'°',iv(r,'rv',0)]
def hprob(k,red):return pct(H[(H.model==k)&(H.instr==3)&(H.red==red)].trend.iloc[0])
page('观测排期','建议的首轮计划为两年 12 夜',f"""
<p class="lead">以冷湖为例，2027 年和 2028 年各取 6 夜。首尾各 3 夜测量长期速度差，中间 6 夜检查曲率与短期变化。使用同一台光谱仪，单夜误差目标为 3 m/s。</p>
<h2>北京时间与速度变化预报</h2>
{tab(['北京时间，曝光中点','高度','7.33 年分支（m/s）','5.81 年分支（m/s）'],[datecell(r)+[iv(a5.iloc[j],'rv',0)] for j,r in a7.iterrows()])}
<p class="note">表中时间为实际北京时间，凌晨观测属于前一晚的夜班。速度以第一次观测为零点，给出中位数和 68% 区间，未叠加测量噪声。采用剔除 ELODIE 后的联合后验。</p>
<h2>这 12 夜最有把握回答什么？</h2>
{tab(['按真实模型分组','7.33 年分支','5.81 年分支','双伴星'],[['白噪声下检出 3σ 斜率']+[hprob(k,0) for k in ['w7','w5','double']],['加活动相关噪声与跨季误差']+[hprob(k,4) for k in ['w7','w5','double']],['三模型强证据判对率']+rates(12,3,'hybrid',df=read('hybrid'))])}
<p class="short">从 2027 年 1 月的三夜起保留交叉相关函数、线平分线、谱线半高宽和活动指标。每季增加稳定标准星校准。2027 年末先做一次联合更新，再根据两周期预报的差异调整 2028 年的时刻。</p>
<div class="box">若 2028 年末仍有多个分支，保留相同仪器延长时间基线。若出现双线或随活动同步变化的速度偏移，先复核光谱和混光模型，再决定是否追加高精度 RV。</div>
<p class="small"><a href="{repo}/tables">分支预报、12 夜方案、其他排期及统计表</a>　·　<a href="{repo.replace('/tree/','/blob/')}/nights.csv">336 个候选夜</a></p>""")
page('方法与复核','模拟如何避免高估判别能力',f"""
<h2>天测与速度的分离</h2>
<p>以 J2017.5 为参考历元，按星等改正 Hipparcos 与 Gaia 参考架定向、自旋及视差差异。沿用前版的帧残差先验、0.6 mas 的 Hipparcos 单点附加误差，以及天测整体方差的逆伽马先验。透视项用一阶几何展开，系统速度以零为中心、50 km/s 为先验尺度，与线性项共同积分。</p>
<p>自由光心尺度在 0.0003–3 au 间对数均匀，偏心率在 0–0.93 均匀，方向各向同性。只用天测预报 RV 时，升交点的两个方向等权。双伴星分别翻转。另一组保留 30 条非 ELODIE 速度，SOPHIE 新旧阶段零点差取 +8 ± 25.2 m/s，白噪声底为 6 m/s。双伴星为两条不交叉的开普勒轨道，未检验长期动力学稳定性。</p>
<h2>注入真值与用于判别的轨道样本分开</h2>
<p>共完成 92 次独立轨道积分，保存 212,000 个末级粒子。主要 RV 验证的两周期窗各取 12 次积分，双伴星取 20 次。按随机种子划分 4 组，每轮从一组注入，另三组构造预测似然。三种模型均先扣除一个未知的新仪器零点，再按误差协方差计算预测概率。没有用真实注入轨道为自身打分。</p>
{tab(['模拟任务','配置数','每类每配置','累计模拟记录'],[['采样、噪声与数据选择初筛',379,768,'873,216'],['加密样本的独立复核',77,'2,048','473,088'],['把两个单伴星周期固定',44,'1,024','135,168'],['全部 336 个可用夜',3,'1,024','9,216'],['推荐的 12 夜组合',5,'2,048','30,720']])}
<p class="note">合计 1,521,408 条情景记录。同一轨道池和随机数在不同排期之间复用，记录数不能当作独立天体数。固定周期仍拟合其余轨道参数。仪器误差 3 m/s、96 夜时，固定周期三类强证据判对率依次为 {'、'.join(rates(96,df=L))}。</p>
<h2>边界条件</h2>
<p class="short">冷湖取东经 93.9°、北纬 38.6°、海拔 4,000 m。每次 30 分钟，目标高度 ≥35°，太阳高度 ≤−18°。月亮在地平线上时月距至少 40°，照明比例 ≥80% 时至少 60°。未扣除天气和排期损失。相关噪声测试加入 4 m/s、20 天指数相关项及每季 3 m/s 的零点误差。</p>
<p class="short">仅用天测初始化的初筛也未达标。部分高精度情形下双伴星的有效模板数接近 1。336 夜压力测试同样未达标，但不足以给出普适的不可行性证明。收到真实速度后，应直接重做联合采样。其他周期、活动和近等质量双星未纳入三选一的注入真值集合。</p>
<p class="small"><a href="{repo}">复算入口</a>　·　<a href="{repo}/posterior">轨道粒子</a>　·　<a href="{repo}/tables">逐项统计及模型诊断</a>　·　附录从第 8 页开始，引用早期结果请注意数据版本。</p>""")
doc='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>HIP 62350 的独立天测检验与速度观测模拟</title><style>'+css+'</style><body>'+''.join(pages)+'</body></html>'
(root/'hip62350.html').write_text(doc)
pdf=HTML(string=doc,base_url=str(Path.cwd())).render()
print('pages',len(pdf.pages))
assert len(pdf.pages)==7
for j,p in enumerate(pdf.pages):
 box=next(b for b in p._page_box.descendants() if getattr(b,'element_tag',None)=='section')
 footer=next(b.position_y for b in box.children if b.element_tag=='footer')
 bottom=max(b.position_y+b.margin_height() for b in box.children if b.element_tag!='footer')
 print(j+1,'clearance px',round(footer-bottom))
out=fitz.open(stream=pdf.write_pdf(),filetype='pdf')
base=Path(sys.argv[1]) if len(sys.argv)>1 else Path('../../Gaia_DR4_Acceleration_CN.pdf')
with fitz.open(base) as doc:
 assert len(doc) in (23,30)
 start=len(doc)-23
 rest=[[k,t,i-start+7] for k,t,i in doc.get_toc() if i>start]
 out.insert_pdf(doc,from_page=start)
out.set_toc([[1,t,j+1] for j,t in enumerate(titles)]+rest)
out.set_metadata({'title':'Gaia DR4 加速度源 | HIP 62350 独立天测检验及 2027–2028 年 RV 模拟','subject':'逐历元天测、轨道简并与观测设计 · 2026-12-23'})
out.save(root/'Gaia_DR4_Acceleration_CN.pdf',garbage=4,deflate=True)
for j in range(7):out[j].get_pixmap(matrix=fitz.Matrix(.94,.94)).save(root/f'p{j+1}.png')
