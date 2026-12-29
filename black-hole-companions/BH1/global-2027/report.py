from pathlib import Path
import pandas as pd,numpy as np,matplotlib.pyplot as plt
from weasyprint import HTML
from scipy.stats import binomtest
from matplotlib.dates import DateFormatter
t=pd.read_csv('dense/rank.csv');t['utc']=pd.to_datetime(t.utc)
for k in [65,75,130,135,155,195]:t['plan_'+str(k)]=1*(t['rank']<=k)
t.rename(columns={'utc':'UTC_mid','Shanghai':'Shanghai_mid','alt':'alt_deg','sun':'sun_alt_deg','moon':'moon_sep_deg','bjd':'BJD_TDB','night':'Paranal_night'}).sort_values('UTC_mid').to_csv('BH1_2027.csv',index=False)
x=pd.concat([pd.read_csv(f) for f in sorted(Path('dense').glob('match_*.csv'))])
rows=[]
for (s,j),h in x.groupby(['case','truth']):
 if j==3:continue
 lo=[binomtest(round(r*384),384).proportion_ci(method='wilson').low for r in h.confirm]
 rows.append([s,j,*[h.epochs[np.minimum.accumulate(np.array(v)[::-1])[::-1]>=.9].min() for v in [h.alias,h.confirm,lo]],h.confirm.iloc[-1]])
m=pd.DataFrame(rows,columns='scenario band alias90 confirm90 lower90 rate210'.split());m.to_csv('summary.csv',index=False)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#92aabe','text.color':'#14334d'})
colors=['#096b80','#d36528','#6452a3']
fig,a=plt.subplots(figsize=(8.2,3.25))
for j,label in enumerate(['1.102 d','1.069 d','10.50 d']):
 h=x[(x.case=='base')&(x.truth==j)]
 a.plot(h.epochs,h.confirm*100,lw=2.4,label=label,color=colors[j])
 a.plot(h.epochs,h.alias*100,lw=1.2,ls=':',color=colors[j])
a.axhline(90,color='#8594a1',ls='--');a.grid(alpha=.14);a.set(xlim=(0,212),ylim=(0,103),xlabel='New ESPRESSO epochs',ylabel='Recovery (%)');a.legend(loc='lower right',frameon=False)
fig.tight_layout();fig.savefig('power.png',dpi=210)
fig,a=plt.subplots(figsize=(8.2,2.95))
for l,r,c in [(135,210,'#a8bacc'),(75,135,colors[1]),(0,75,colors[0])]:
 z=t.iloc[l:r];a.scatter(z.utc,z.utc.dt.hour+z.utc.dt.minute/60,s=14,c=c,label=f'{l+1}–{r}')
a.xaxis.set_major_formatter(DateFormatter('%b'));a.set(ylabel='Midpoint (UTC hour)',ylim=(-.45,12));a.legend(ncol=3,frameon=False,loc='upper right');a.grid(alpha=.16)
fig.tight_layout();fig.savefig('season.png',dpi=210)
def table(headers,rows):
 return '<table><tr>'+''.join('<th>'+j+'</th>' for j in headers.split('|'))+'</tr>'+''.join('<tr>'+''.join('<td>'+str(j)+'</td>' for j in row)+'</tr>' for row in rows)+'</table>'
def page(i,t):return f'<section><b>BH1　 /　 0{i}　　 GAIA DR4　4373465352415301632　　 •　　 ESPRESSO</b><h1>{t}</h1>'
css="""@page{size:A4;margin:16mm 17mm 17mm;@bottom-left{content:'GAIA BH1    /    证据与观测设计       ·       2026.12.29';font-size:8pt;color:#526d7d}@bottom-right{content:'2027   /   ' counter(page);font-size:9pt}}body{font:10.2pt/1.57 'Noto Sans CJK SC';color:#19334a;margin:0}section{break-before:page}b,h2{color:#066b78}b{font-size:9pt}h1{font-size:20pt;margin:9px 0 15px}h2{font-size:13pt;margin:15px 0 6px}p{margin:7px 0}div{background:#e6f4f3;padding:10px 14px;border-left:4px solid #118481}table{border-collapse:collapse;width:100%;font-size:9.3pt;margin:8px 0}th,td{text-align:left;padding:5px;border-bottom:1px solid #cedee5}th{background:#1d4058;color:white}small{display:block;color:#506679;font-size:8.7pt}img{display:block;width:100%}"""
e=pd.read_csv('evidence.csv');names=['1.102 天','1.069 天','10.50 天','全频段']
res=[[names[i],f'{np.exp(r.lnBF_white):.2f}',f'{e.iloc[i+4].BF:.2f}',f'{r.BF:.3f}',f'{r.lnBF_mix:+.2f}',f'{r.minBF:.2f}–{r.maxBF:.2f}'] for i,r in e.head(4).iterrows()]
s=page(1,'Gaia BH1 的三个周期能否区分？')+'''<div>现有数据没有确认行星。在 0.95–12.5 天搜索域内，含一颗行星模型相对无行星模型的贝叶斯因子约为 0.50。限定候选窗口后，1.102 天与 1.069 天的证据比仅为 1.05，远小于数值积分的不确定性所允许的变化。</div>
<h2>使用相同数据与零模型比较</h2>'''+table('周期范围|白噪声 BF|开普勒 BF|三体 BF|三体 ln BF|分块 BF 范围',res)+'''<small>白噪声列保留活动回归与已估计的仪器抖动，使用三体响应。开普勒、三体两列均对噪声模型平均。分块范围反映数值波动，不能作为后验可信区间。</small>
<p>三个窗口以 1.10187086、1.06921297 和 10.50002211 天为中心，各自在频率 ±0.0025 天⁻¹ 内均匀积分。前者与第三个峰的频率和接近恒星日频率。第二个峰在移除活动回归后增强，需要独立检验。</p>
<p>窗口来自已有数据，因此局部 BF 只回答限定周期后的问题。全频段采用独立的对数均匀周期先验，已包含三个窗口，不能与它们再相加。若全频段模型与零模型先验等权，零模型的后验概率约为 66%。</p>
<h2>为什么证据弱于白噪声下的结果</h2>
<p>64 次 Gaia DR4 沿扫描观测和 169 条 RV 共同约束黑洞轨道。46 条 ESPRESSO 观测按 2023、2025 两季设零点，季内标准化 Hα、Na、Ca H&amp;K 和色散速度指标，四个共用斜率的先验标准差为 3 m/s。尚未加入 2026 年未取得的曝光。</p>
<p>在 ESPRESSO 上对平方指数高斯过程振幅 0、2、4、8 m/s，时间尺度 0.6、5、25 天和额外白噪声 0、3、6 m/s 的 36 种组合等权积分。相关噪声与活动可解释一部分短时变化。仅读取非零 GP 子集时，三个窗口的 BF 分别约为 3.91、3.63 和 2.41。</p>
<h2>证据的适用范围</h2>
<p>这是条件于主轨道局部线性化及基准抖动的近似全频段积分。与附后旧版的局部 ΔBIC 计算不同，此处对周期、质量及轨道几何按先验平均。10.50 天窗口有效样本量仅约 36，尤其不宜精细排序。</p></section>'''
s+=page(2,'达到 90% 成功率需要多少个新历元？')+'''<div>基准情景设行星初始半振幅 K = 5 m/s，目标高度 55° 时白噪声为 4 m/s，相关噪声为 2 m/s。独立的 2027 年数据若要检验两个短周期，建议按 135 个有效历元规划。这个预算无法保证识别 10.50 天。</div><img src="power.png"><small>实线为正确区分且通过无行星检验的比例，点线只要求区分三个窗口。两项重合时只见实线。灰线为 90%。</small>'''+table('真实周期|区分混叠|通过两项检验|对应成功率及 95% 区间|保守预算',['1.102 天|130|130|90.6%（87.3–93.2%）|135'.split('|'),'1.069 天|60|65|90.1%（86.7–92.7%）|75'.split('|'),'10.50 天|未达到|未达到|210 次为 84.1%（80.1–87.4%）|未达到'.split('|')])+'''<h2>如何解读“最少”</h2>
<p>每个周期与无行星对照各 384 次。按排程优先级每 5 个历元测试一次，取该点及后续所有测试点直到 210 次都达到 90% 的首个点。保守预算要求各点 Wilson 95% 区间下限也达到 90%。区间仅近似反映有限试验的波动，未校正多次检查。这些是给定排程下的网格门槛。</p>
<p>区分要求正确窗口的证据超过另外两个窗口证据之和的 100 倍。第二项还要求它相对无行星模型的 BF 超过 150。基准下 65、130、210 次各自有 0/384 个空试验误报，单个固定预算的单侧 95% 上界约为 0.78%。210 次时，10.50 天注入有 1/384 被高置信误判到其他窗口。</p>
<p>检验仅用 2027 年新数据判别三个预先指定的窗口，历史观测用于主轨道约束。完整确认仍需重做全频段搜索、活动和仪器排查，并检验跨季相位及长期动力学稳定性。</p></section>'''
def fmt(v):return '—' if pd.isna(v) else str(int(v))
rows=[]
for k,a,b,c in [('best',5,3,2),('base',5,4,2),('noisy',5,5,2),('historical',4.5,5.5,2),('gp4',5,4,4),('weak',3,4,2),('strong',7,4,2)]:
 h=m[m.scenario==k];rows.append([a,b,c,*map(fmt,h.confirm90),f'{100*h.rate210.iloc[2]:.1f}%'])
s+=page(3,'精度、活动与三体扰动如何影响预算')+table('K|白噪声|GP 振幅|1.102 天|1.069 天|10.50 天|长周期 210 次',rows)+'''<small>前三列单位均为 m/s。后三个周期列为通过双重门槛所需的有效历元数，横线表示至 210 次仍未达到。末列为 10.50 天的确认率。各情景沿用同一排程。</small>
<h2>先校准单次精度，再决定是否扩大计划</h2>
<p>历史两季 ESPRESSO 含抖动的误差中位数为 5.46 和 5.50 m/s。将 5.5 m/s 作为未来白噪声并另加 GP 是偏保守的压力测试。若 K = 4.5 m/s，1.069 天需 155 次，1.102 和 10.50 天在 210 次时也只有 75.8% 和 63.8%。建议先检验能否达到 4 m/s，再分配大批观测。</p>
<h2>三体信号与模板分开生成</h2>
<p>恒星与黑洞分别取 0.93、9.3 个太阳质量。REBOUND 的 WHFast 用 Jacobi 初值和内周期的 1/20 步长，从 2022 年首批高精度观测传播至 2027 年。起始前的 Gaia 和早期 RV 用开普勒响应。剔除进入 0.99 个太阳半径或越过 7 au 退出条件的模板。这个筛选仅针对观测时间跨度。</p>
<p>偏心率服从截断于 0.5 的 Beta(0.867, 3.03)，方向各向同性，节点、相位和近心角均匀，互倾角随之变化。历史积分用 15 个地球质量的响应线性缩放，质量先验为 1–300 个地球质量对数均匀，48 点求积。各局部窗口抽 2,048 组，全频段 6,144 组，分别保留 2,024、2,028、1,826 和 5,388 组。</p>
<p>预测排除 |cos i| ≥ 0.95 的近面朝轨道，按初始 K 缩放。回收用另一组 Sobol 模板，每窗筛选前 2,048 组，对带符号振幅取标准差 5 m/s 的零均值高斯先验，边际化新零点。三体注入配正弦回收时，10.50 天在 210 次为 80.2%，改用三体模板后为 84.1%。有限模板分辨率也会影响结果。</p>
<small>预测使用已知噪声协方差、5 天 GP 时间尺度和历史黑洞轨道局部协方差。未模拟未知活动周期、天气损失、仪器变更或潮汐演化。线性缩放忽略质量改变导致的相位反馈。</small></section>'''
s+=page(4,'2027 年在 Paranal 如何安排观测')+'''<img src="season.png"><small>颜色表示观测优先级。横轴为 UTC 日期，纵轴为曝光中点。每个预算都从整个观测季选取时段，不能按日期截取前若干次。</small>
<h2>优先覆盖不同的时角</h2>
<p>按半小时网格筛选目标高度 &gt;36°、太阳高度 &lt;−19°、月距 &gt;35° 的中点。每夜从早、中、晚时段选择，最多两次，间隔至少 2.16 小时。对三个频率及其附近五组偏移量，逐次最大化正余弦与零点参数的信息矩阵对数行列式增益。误差按大气质量平方根调整。</p>'''+table('优先级范围|有效历元|覆盖夜数|同夜双测夜数|净曝光（假设 900 秒）',[[f'1–{i}',i,t.head(i).night.nunique(),i-t.head(i).night.nunique(),f'{i/4:g} 小时'] for i in [65,75,130,135,155,210]])+'''<p>例如 4 月 16 日 UTC 05:30 和 09:30，6 月 6 日 02:00 和 08:30，6 月 16 日 01:30 和 07:30 都在前 65 个优先时段内。这样的间隔可让两个日混叠解预测不同的速度。</p>
<h2>相同预算下的排程对照</h2>
<p>固定 130 次，用同一个正弦回收器，优化、随机单夜一次、每夜近中天序列对 1.102 天的确认率分别为 87.2%、74.7%、6.3%，对 10.50 天为 64.3%、56.5%、13.0%。三个策略的季节覆盖也有差异。对单独的 1.069 天，三者均超过 98%。</p>
<small>BH1_2027.csv 按 UTC 排序，按 rank ≤ 预算筛选。时刻为几何可见的建议中点，未包含开销、ESPRESSO 实际开放夜、ETC 或整段曝光检查。数据来源、光谱处理、原质量–周期图与全样本分析附后。已有峰的证据与观测预算以本次更新为准。</small></section>'''
HTML(string='<style>'+css+'</style>'+s,base_url=str(Path.cwd())).write_pdf('new.pdf')
