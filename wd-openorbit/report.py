"""Regenerate the published Chinese report from the frozen tables. Run after validate.py."""
from pathlib import Path
import base64,io
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from weasyprint import HTML

base=Path(__file__).resolve().parent
def rd(name):
    return pd.read_csv(base/'data'/name)
a=rd('acceleration_audit.csv')
w=rd('wd_parent.csv')
s=rd('screen.csv')
d=s[s.dark_Mj<80]
q=rd('refits.csv')
r=rd('followup.csv')
ep=rd('predictions.csv.gz')
assert len(a)==171 and len(s)==46 and len(d)==4 and len(q)==12
assert d.source_id.tolist()==q.source_id.tolist()[:4]==r.source_id.tolist()
c='#0e716c';y='#be5526';b='#153754';g='#526a7a'
plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','axes.spines.right':False,'axes.spines.top':False,
                     'axes.edgecolor':'#b3c6cd','axes.labelcolor':b,'ytick.color':g,'xtick.color':g,
                     'legend.frameon':False,'xtick.major.size':2,'ytick.major.size':2,'svg.fonttype':'path'})
def img(fig):
    stream=io.BytesIO()
    fig.savefig(stream,format='svg',bbox_inches='tight',pad_inches=.05)
    plt.close(fig)
    return '<img src="data:image/svg+xml;base64,'+base64.b64encode(stream.getvalue()).decode()+'">'
def cutfig():
    fig,(ax,bx)=plt.subplots(1,2,figsize=(7.35,2.27),gridspec_kw={'wspace':.32})
    ax.scatter(a.distance_pc,a.absolute_g_mag,s=10,alpha=.76,c=c,linewidths=0)
    t=np.arange(21,520)
    ax.plot(t,23-5*np.log10(t),color=y,lw=1.45,label='G = 18')
    ax.set(xlim=(0,520),ylim=(15.8,9),xlabel='Distance (pc)',ylabel='Absolute G (mag)')
    ax.legend(loc='lower right')
    v=a.significance
    cnt=[(v<=6).sum(),((v>6)&(v<=8)).sum(),((v>8)&(v<=10)).sum(),((v>10)&(v<=15)).sum(),((v>15)&(v<=20)).sum(),(v>20).sum()]
    bars=bx.bar(['5–6','6–8','8–10','10–15','15–20','>20'],cnt,color=[y,c,c,c,c,c],width=.75)
    bx.bar_label(bars,padding=3,color=b)
    bx.set(ylabel='WD candidates',xlabel='NSS significance',ylim=(0,67))
    bx.tick_params(axis='x',labelsize=8)
    return img(fig)
def massfig():
    from cooling import mass
    fig,ax=plt.subplots(figsize=(7.4,2.23))
    m=np.linspace(.18,1,200)
    ax.axhspan(13,80,color='#e3f3ef')
    ax.axhline(80,color=g,lw=.9,ls='--')
    ax.axhline(13,color=g,lw=.9,ls='--')
    ax.axvline(.6,color='#b6c4cb',lw=.9)
    for l,z,color in zip('ABCD',d.itertuples(),[c,y,'#4c68ad','#812f58']):
        ax.plot(m,mass(z.fm,m),color=color,lw=1.8,label=l)
        ax.scatter(z.single_m,z.dark_Mj,s=32,color=color,edgecolor='white',zorder=4)
    ax.set(xlim=(.18,1.0),ylim=(0,180),xlabel=r'Assumed primary mass ($M_\odot$)',ylabel=r'Dark companion ($M_{\rm Jup}$)')
    ax.legend(ncol=4,loc='upper left')
    return img(fig)
def epochfig():
    fig,axes=plt.subplots(2,1,figsize=(7.45,2.7),sharex=True,gridspec_kw={'hspace':.19})
    u=ep[ep.source_id==int(d.source_id.iloc[0])]
    for ax,key,label,clr in zip(axes,['jerk_al','blind_al'],['9p polynomial','Kepler orbit'],[y,c]):
        ax.axhline(0,color='#a2b4c2',lw=.8)
        ax.errorbar((u.t_ast_yr-u.t_ast_yr.min())*365.25,u.ast_obs-u[key],u.sigma,fmt='o',ms=2.6,lw=.75,color=clr)
        ax.text(.015,.83,label,transform=ax.transAxes,color=b,fontsize=8,bbox=dict(fc='white',ec='none',alpha=.84,pad=1))
        ax.set(ylim=(-2.6,2.6),ylabel='AL (mas)')
    axes[1].set_xlabel('Days since first accepted transit')
    return img(fig)
def tb(cols,rows,cls=''):
    return '<table class="'+cls+'"><thead><tr>'+''.join('<th>'+x+'</th>' for x in cols)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+str(v)+'</td>' for v in row)+'</tr>' for row in rows)+'</tbody></table>'
pages=[]
def page(k,label,head,deck,body):
    pages.append(f'<section><div class="top"><b>GAIA DR4　 /　OPENORBIT</b><span>白矮星伴星搜索　　 2026.12.22</span></div><div class="tag">{k:02d} 　 {label}</div><h1>{head}</h1><div class="deck">{deck}</div>{body}</section>')
def box(title,txt):
    return f'<div class="box"><b>{title}</b>　{txt}</div>'
def cap(txt):return '<div class="caption">'+txt+'</div>'

page(1,'选源效应','为什么 NSS 的白矮星加速度解少？',
'白矮星本身很暗。DR4 对加速度候选设置了 G &lt; 18 的交付门槛，随后还要检验视差、曲率显著性和拟合质量。仅靠已发布数量，无法判断长周期伴星的发生率。',
cutfig()+cap('图 1　左图为既有单源样本的 171 个白矮星候选。橙线是忽略消光的星等边界。右图按 NSS 显著性分组，区间左开右闭。不同区间宽度不同，纵轴为源数。')+
'''<h2>哪些白矮星最容易被漏掉</h2>
<p>忽略消光时，最远距离为 10<sup>(23−M<sub>G</sub>)/5</sup> pc。一个 M<sub>G</sub> = 12 的白矮星到 158 pc 就碰到门槛，M<sub>G</sub> = 14 时只到 63 pc。绝对星等暗两等，均匀空间分布下的可见体积缩小约 16 倍。171 个源中只有 18 个 M<sub>G</sub> &gt; 13，全部在 100 pc 内。</p>
<h2>从 AGIS 拟合到 NSS 发布</h2>'''+tb(['环节','与本研究有关的要求，详见文献 [1–3]'],[
['AGIS 拟合','对大量源拟合十参数，含伪色、两维加速度及其变化率。'],
['交付候选','G &lt; 18，视差 &gt; 0.5 mas，视差信噪比 &gt; 20，有效观测时段数 &gt; 11，加速度或变化率的二维显著性 &gt; 3，误差椭球最大半轴 &lt; 100 mas。'],
['NSS 验证','显著性 &gt; 5、gof &lt; 25、视差信噪比 &gt; 20、自由度 ≥ 20。模型还须通过共用质量检验、BIC 比较与后处理。']],'words')+
box('实测分布','171 个源中 57 个显著性在 5 到 6 之间。最终 G 有 4 个略高于 18，最高 18.0092。处理时使用的星等未逐源核实，不能按最终 G 严格复现边界。'))
page(2,'统计口径','153、171 和 455 分别指什么？',
'从 NSS 的加速度表出发，可以找到缺少轨道的系统。从 OpenOrbit 出发，每个入选目标已经有一条光心轨道。这两个样本回答不同问题。',
'''<h2>从 NSS 出发　已有的白矮星加速度名单</h2>
<p>此前按颜色星等筛选的宽样本含 3,460 条系统或分量记录，涉及 3,421 个不同白矮星候选。其中已分辨双星有 3,269 条分量记录，多轨道表有 20 条。这些记录不能都算作白矮星自身的单源加速度测量。本次只取主加速度表中的 171 个单源，并未重新普查全天白矮星。</p>'''+
tb(['NSS 天测轨道','OpenOrbit 有轨道','OpenOrbit 无轨道','合计'],[
['有替代轨道','6','7','13'],['无','5','<b>153</b>','158'],['合计','11','160','171']])+
'''<p>171 个解都是 JerkColour。这里的“仅有加速度”允许加速度随时间变化。153 个源在两表均无天测轨道，152 个通过原表的高质量颜色星等标记。另 5 个有 OpenOrbit 轨道，3 个无警告，2 个有警告。不能据此排除光谱轨道或其他编目的记录。</p>
<h2>从 OpenOrbit 出发　白矮星冷却序列上的 455 个源</h2>'''+
tb(['按优先级互斥分类','论文 [4]','本次复核','本次 G ≥ 18'],[
['NSS 常规天测轨道','373','373','195'],['仅替代轨道或约束较差的轨道','36','36','10'],['仅有 NSS 加速度表记录','2','3','0'],['未匹配所查天测轨道和加速度表','44','43','37']])+
'''<p>455 个系统有 9 个匹配独立加速度表，其中 6 个还具有替代轨道。剩下 3 个的 OpenOrbit 周期是 89.32、175.49、1,860.03 天。另 4 个系统在多轨道表中有包含加速度或其导数的轨道模型，未计入 9 个。原 G &lt; 16 五源表中两例同时有加速度和替代轨道，也不能归到仅有加速度组。</p>'''+
box('关于论文的 44 个源','两种分类的后两组合计均为 46。缺少论文逐源标签，无法定位差异。本次按重建的 43 + 3 全部复核，不声称精确找回论文的 44 个编号。'))
page(3,'信号与搜索策略','一颗木星能留下多大的曲率？',
'对于不可见伴星，主星的瞬时角加速度上限由伴星质量、当时的真实间距和距离决定。单凭加速度幅值无法唯一反演质量和轨道。',
'''<div class="formula">α<sub>max</sub> ≈ 0.030 mas yr⁻² × (M₂ / M<sub>Jup</sub>) × (5 au / r)² × (50 pc / d)</div>
<p>这是 GM₂/r² 除以距离的角尺度。天球投影会使信号变小。对 0.6 太阳质量白矮星，5 au 圆轨道约为 14.4 年。DR4 的 5.5 年观测窗只覆盖约 38%，有限时间拟合的曲率可与瞬时值不同。</p>'''+
tb(['伴星质量','5 au，50 pc','10 au，50 pc','5 au，100 pc'],[
['1 倍木星质量','0.030','0.0075','0.015'],['10 倍木星质量','0.30','0.075','0.15'],['50 倍木星质量','1.51','0.38','0.75']])+
cap('表内为瞬时角加速度上限，单位 mas yr⁻²。假设伴星在 G 波段不发光。')+
'''<p>距离 30–75 pc 的 28 个已发布样本，赤经和赤纬方向的加速度误差中位数分别为 0.0356 与 0.0292 mas yr⁻²。50 pc、5 au 处的一颗木星所给信号只与单轴误差相当。这是数量级比较，已入选样本的误差分布不能代替完备性计算。</p>
<h2>如何找回遗漏的信号</h2>
<p><b>1　从体积受限的白矮星母样本出发。</b> 先做 100 pc，再按距离、颜色、G 与扫描覆盖分层扩展。171 个加速度源中 158 个 RUWE &lt; 1.4，不能以 RUWE &gt; 1.4 作为入口。另设已分辨双星组，用相对天测约束宽伴星贡献。</p>
<p><b>2　逐历元比较非线性运动。</b> 对近邻高自行恒星先计入透视加速度和 RV 误差。比较五参数、恒加速度、含变化率和轨道模型，检查像窗混叠、扫描角相关误差与交叉验证。亮度相近的双白矮星还会因光心抵消而减弱信号。</p>
<p><b>3　按真实扫描时刻注入。</b> 在各层注入不同周期、质量、偏心率、取向和光比，使用无注入对照校准误报率。分别记录显著曲率、正确周期和通过 NSS 门槛的概率。</p>'''+
box('优先补查','43 个无对应 NSS 解的 OpenOrbit 源中，37 个最终 G ≥ 18，另外 6 个中有 5 个的周期不足 160 天。短周期振荡可在长基线内平均掉。该分组不能量化所有白矮星的漏检率。'))

page(4,'暗伴星假设','哪些源会落入褐矮星质量区间？',
'按标称轨道计算，43 + 3 个源中没有可靠行星。采用单星冷却模型估计主星质量时，有 4 个源值得复查。它们都存在双白矮星解释。',
tb(['代号','Gaia DR4 source_id','G','周期 / 天','a₀ / mas','a₀ / σ'],[
[l,t.source_id,f'{t.phot_g_mean_mag:.2f}',f'{t.period:.1f} ± {t.period_error:.1f}',f'{t.semi_major_axis:.3f}',f'{t.snr:.1f}'] for l,t in zip('ABCD',d.itertuples())])+
cap('A 为 NSS 加速度源，B、C、D 未匹配 NSS 天测轨道和加速度表。周期和光心半长轴取自 OpenOrbit。')+
massfig()+cap('图 2　曲线固定标称光心轨道与校正视差，仅改变主星质量。圆点标出单星冷却网格的近似解。浅色区域采用 13 至 80 倍木星质量作筛选区间。')+
tb(['源','单星 M₁','对应 M₂','M₁ = 0.60','M₁ = 0.65','临界 M₁'],[
[l,f'{t.single_m:.3f}',f'{t.dark_Mj:.1f}',f'{t["Mj_M1_0.60"]:.1f}',f'{t["Mj_M1_0.65"]:.1f}',f'{t.M1crit_80:.3f}'] for l,(_,t) in zip('ABCD',d.iterrows())])+
cap('主星单位为太阳质量，伴星单位为木星质量。临界主星质量使伴星恰好为 80 倍木星质量。')+
'''<p>若 M₁ = 0.60，43 个未匹配源中仅 B 低于 80；改用 0.65 后一个也没有。即使 M₁ = 0.15，46 个源的标称伴星质量仍全部大于 13。质量由 f = (a₀/ϖ)³ / P² = M₂³ / (M₁ + M₂)² 反演，角度同单位、周期用年、质量用太阳质量。这里没有光谱质量函数的 sin³i。</p>'''.replace('80；','80，')+
box('一个反例','论文举例的 2049898387570046336 周期约 156.22 天，f = 0.153 太阳质量。即使让主星质量趋近零，暗伴星的标称质量也超过 80 倍木星质量。'))

page(5,'真实 Gaia DR4 逐历元复核','找回了周期，能排除加速度模型吗？',
'下载成功的 12 个低质量函数源共有 1,059 条过境记录，合并筛选后使用 942 条，覆盖 A–D。另 34 个源只做星表级检验。相同 Gaia 观测的重复拟合不提供独立探测证据。',
epochfig()+cap('图 3　A 的 79 个过境。上图为含加速度变化率模型的沿扫描方向残差，下图为开普勒轨道残差。误差棒使用校准后的形式误差。两个模型都能描述主要曲率。')+
tb(['源','过境','覆盖圈数','盲搜 P / 天','ΔBIC₇','ΔBIC₉','预测胜出'],[
[l,t.n,f'{t.cycles:.2f}',f'{t.blind_P:.2f}',f'{t.dbic7:.1f}',f'{t.dbic9:.2f}',f'{t.wins}/5'] for l,t in zip('ABCD',q.itertuples())])+
cap('ΔBIC 为多项式模型 BIC 减去轨道 BIC，正值偏向轨道模型。七参数含恒加速度，九参数加入其变化率。它们采用合并过境，未复刻 AGIS 逐 CCD、含伪色的十参数解。')+
'''<h2>把相邻观测作为一组，按时间分为五段</h2>'''+
tb(['源','留一段的周期范围 / 天','M₂ 范围 / 木星质量','预测损失降低'],[
[l,f'{t.p_min:.0f} – {t.p_max:.0f}',f'{t.m_min:.1f} – {t.m_max:.1f}',f'{t.gain:+.0%}'] for l,t in zip('ABCD',q.itertuples())])+
cap('在全样本最优周期的 0.55–1.80 倍范围内重拟合。质量采用 M₁ = 0.60 太阳质量。范围为五次重拟合的极值，不是置信区间。负值表示预测变差。')+
box('复核结论','A 和 C 的周期上限触及或接近搜索边界。B 虽有较好的预测表现，仍有 2.39 天竞争峰，且主星质量假设会改变分类。C 的轨道与九参数模型几乎打平。'))

page(6,'双白矮星污染','光心的小轨道可以来自两颗发光恒星',
'只要质量占比 B 与 G 波段光通量占比 β 接近，光心轨道就会缩小。A 的双白矮星示例中，B ≈ 0.427，β ≈ 0.364，光心轨道仅为相对轨道的约 6%。',
'''<div class="formula">a₀ = ϖ × a<sub>rel</sub> × | B − β |　　B = M₂ / (M₁ + M₂)</div>'''+
tb(['源','两星质量 / 太阳质量','温度 / K','β','模型 a₀ / mas','观测 a₀ / mas'],[
[l,f'{t.wd1_m:.3f} + {t.wd2_m:.3f}',f'{t.wd1_T:.0f} / {t.wd2_T:.0f}',f'{t.beta_G:.3f}',f'{t.pair_a0_mas:.3f}',f'{t.semi_major_axis:.3f}'] for l,t in zip('ABCD',d.itertuples())])+
'''<p>表中每行是一种能复现合成亮度、颜色和光心轨道的双白矮星组合。对 A，额外检查 BP + RP − 2G，该值观测为 −0.151 mag，单星与双星模型均约为 −0.142 mag。三波段在这里难以区分两种模型。</p>
<h2>优先用分辨谱线和多历元 RV 检验 A</h2>'''+
tb(['源','暗伴星 K₁','双白矮星 K₁','双白矮星 K₂','ΔJ','ΔW1'],[
[l,f'{t.K_dark_kms:.2f}',f'{t.K_DWD1_kms:.2f}',f'{t.K_DWD2_kms:.2f}',f'{t.delta_J:+.3f}',f'{t.delta_W1:+.3f}'] for l,t in zip('ABCD',r.itertuples())])+
cap('K 为模型预言的分量速度半振幅，单位 km/s。Δ 为双星减单星的合成绝对星等，单位 mag。J 和 W1 是预测值，未使用实测红外通量。')+
'''<p>若 A 为单白矮星加暗伴星，其 RV 半振幅预期约 0.96 km/s。示例双白矮星的两条谱线应呈反相变化。应先取得有足够信噪比的光谱判断大气类型和 log g，再选多个轨道相位复测。合成谱线的质心可能仍接近光心速度，需拟合双分量线型，并允许引力红移不同。</p>
<p>示例模型中，C 的 W1 差异最大。可用自行传播的位置复核红外测光、邻星混叠及上限，再与重力和半径联合约束。冷却年龄未强制共生演化，示例仅检验简并，不能确认双白矮星身份。</p>'''+
box('证据缺口','未取得可用于这批目标的独立光谱或外部多波段测光。Gaia 测光与天测不能排除双白矮星，当前没有足以列为可靠行星或褐矮星的源。'))

page(7,'方法与可复现性','证据范围与数据来源',
'本次重试未能重新下载 175 列的完整 FITS。分析使用已缓存的 311 个分片，覆盖 OpenOrbit v2.4 的 4,141,690 个不同源及所需 38 列。逐片记录数和散列值随代码提供。',
'''<h2>样本和模型</h2>
<p><b>选源。</b> 用观测 G、BP−RP 和校正视差计算 M<sub>G</sub>。采用 M<sub>G</sub> &gt; 3.25(BP−RP) + 9.625 得到 1,940 个源。要求 flag_bits = 0 后余 460 个，再取 M<sub>G</sub> ≤ 17 得到 455 个。改用原始拟合视差，第一步为 1,937 个，最后 455 个编号不变。按 DR4 整数编号核对 NSS 双体、多轨道及加速度主表和补充表。</p>
<p><b>冷却模型。</b> 使用 Montréal 2021 DA、DB 合成测光网格，以 G3 波段近似 DR4，温度 3,700–90,000 K，log g 取 7–9，冷却年龄小于 138 亿年。双星各质量取 0.45–1.20 太阳质量。单星估计未专门拟合低质量氦核演化，低质量结果尤其依赖模型。</p>
<p><b>拟合诊断。</b> 比较绝对 G、BP−RP、ln(f<sup>1/3</sup>)，计入共同视差引起的协方差和 0.05、0.04 mag 的测光误差下限。未使用完整轨道协方差。43 个中 42 个、另 3 个全部可找到残差平方和小于 9 的双星组合。该阈值只用于筛查。取 A<sub>G</sub> = 0，另试 0.1 和 0.3 mag，令 E(BP−RP) = 0.5 A<sub>G</sub>。</p>
<p><b>时序。</b> 用 gaiamock 归并过境并标定误差。在 2–5,000 天范围内，取最多六个圆轨道峰，以三个偏心率和相位组合初始化，联立拟合天测及轨道项。采用固定形式误差，未联合处理透视加速度与额外噪声。12 个源中有一个源的过境数比原表多 1，A–D 的数量均吻合。</p>
<h2>代码、数据与参考文献</h2>
<div class="refs">
<p>[1] ESA　<a href="https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_proc/ssec_cu3ast_accel_solutions.html">Gaia DR4 §4.4.9　AGIS 加速度解与交付条件</a></p>
<p>[2] ESA　<a href="https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_astrobin/ssec_cu4nss_astrobin_processing.html">Gaia DR4 §11.2.3　模型比较与发布流程</a></p>
<p>[3] ESA　<a href="https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_astrobin/ssec_cu4nss_astrobin_models.html">Gaia DR4 §11.2.4.2　JerkColour 定义及验证阈值</a></p>
<p>[4] El-Badry et al. (2026)　<a href="https://arxiv.org/pdf/2612.30798">OpenOrbit，§5 与图 13</a>　·　<a href="https://github.com/kareemelbadry/gaiamock">gaiamock</a></p>
<p>[5] <a href="https://www.astro.umontreal.ca/~bergeron/CoolingModels/">Montréal 白矮星冷却模型</a>　·　<a href="https://github.com/cylammarco/WDPhotTools">WDPhotTools 表格副本</a></p>
</div>'''+box('可复现材料','<a href="https://github.com/phillippro/Gaia-DR4/tree/main/wd-openorbit">Gaia-DR4 / wd-openorbit</a>　含样本、加速度名单、过境数据、模型及检验程序。感谢 ESA Gaia、DPAC 与 OpenOrbit 团队。'))
css="""
@page{size:A4;margin:14mm 18mm 16mm;@bottom-left{content:"TDLI    /    Gaia DR4     ·     白矮星天测研究";font:9pt "Noto Sans CJK SC";color:#60788b}@bottom-right{content:counter(page)"    /    "counter(pages);font:9pt "DejaVu Sans";color:#0e716c}}
body{font:10.4pt/1.6 "Noto Sans CJK SC",sans-serif;color:#213d50;margin:0}
section{break-before:page}section:first-child{break-before:auto}
.top{display:flex;justify-content:space-between;border-bottom:1.6pt solid #153754;padding-bottom:5pt;font-size:9pt;color:#566b7a;letter-spacing:.6pt}
.top b{color:#123853;font-family:"DejaVu Sans";letter-spacing:1pt}
.tag{font-weight:bold;color:#08716d;font-size:10pt;margin-top:13pt;letter-spacing:1pt}
h1{font-size:21pt;line-height:1.33;color:#123853;margin:3pt 0 6pt;letter-spacing:-.4pt}
.deck{font-size:11.25pt;color:#395870;margin-bottom:11pt;line-height:1.65}
h2{font-size:13pt;line-height:1.5;color:#0e716c;margin:11pt 0 4pt}
p{margin:5pt 0}img{display:block;width:99%;margin:7pt auto}
table{width:100%;border-spacing:0;border-collapse:collapse;font-size:9.5pt;line-height:1.45;margin:8pt 0 7pt;font-variant-numeric:tabular-nums}
td,th{padding:5pt 6pt;text-align:right;border-bottom:.6pt solid #d5e2e7}
th{color:white;background:#153754;font-size:9pt}
tr:nth-child(even){background:#eff5f6}td:first-child,th:first-child{text-align:left;white-space:nowrap}
table.words td,table.words th{text-align:left;vertical-align:top}
.box{padding:9pt 11pt;margin:10pt 0 0;background:#e7f4f1;border-left:2.8pt solid #0e716c;line-height:1.58;font-size:10.2pt;color:#174541}
.caption{color:#526b7c;font-size:8.9pt;line-height:1.48;margin:5pt 0 9pt}
.formula{text-align:center;font-size:12.5pt;font-weight:700;background:#edf4f7;padding:8pt 4pt;margin:7pt 0 10pt}
section:nth-child(4) img{width:89%}section:nth-child(5) img{width:83%}section:nth-child(4) td,section:nth-child(5) td{padding:3pt 4pt}section:nth-child(4) .caption,section:nth-child(5) .caption{margin:3pt 0 5pt}section:nth-child(5) h2{margin-top:7pt}section:nth-child(7) p{line-height:1.75;margin:6pt 0}
.refs p{font-size:9.25pt;margin:2.8pt 0}a{color:#076b71;text-decoration:underline}sub,sup{line-height:0;font-size:75%}
"""
if __name__=='__main__':
    html='<html lang="zh-CN"><meta charset="utf-8"><title>Gaia DR4 白矮星加速度与 OpenOrbit 伴星复核</title><style>'+css+'</style><body>'+''.join(pages)+'</body></html>'
    HTML(string=html).write_pdf(base/'WD_OpenOrbit_DR4_CN.pdf')
