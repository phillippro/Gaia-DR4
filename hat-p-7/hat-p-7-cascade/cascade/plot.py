import numpy as np,pandas as pd, matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties
font=FontProperties(fname='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc')
teal='#06776d';red='#ad4626';navy='#12324d';grey='#6c7e90'
def line(y,txt,size=10,c=navy,x=.074):f.text(x,y,txt,fontproperties=font,fontsize=size,color=c)
def para(y,txt):
 for i,s in enumerate(txt.split('|')):line(y-.024*i,s,9.8)
def page(n,title):
 global f
 f=plt.figure(figsize=(8.27,11.69))
 line(.946,'HAT-P-7    /    REBOUND + REBOUNDx     •     PAIRED EXPERIMENTS                       2026-12-19     /    0'+str(n),9.5,teal)
 line(.89,title,19)
def save():
 pdf.savefig(f);plt.close(f)
pdf=PdfPages('HAT-P-7_cascade.pdf')
page(1,'远伴星 B 能触发轨道激发，迁移增益仍未确定')
line(.843,'配对模拟出现了偏心率级联的早期迹象。下述两批直接积分中未形成热木星。',12,red)
para(.802,'从不含试验性 KPF 的联合后验中按权重抽取 32 组参数。在同一组内，仅改变是否加入远伴星 B。|主星 A、行星前身 b 和中间恒星 c 构成三体对照。有 B 时构成四体。两种计算回答不同的问题。')
line(.723,'01    直接积分  /  32 对，各至 1 万年或终止事件',13,teal)
for j,row in enumerate([['结果','形成热木星','触及瓦解界限','超过 100 au','其他近遇','保留至终点'],['无 B','0','0','7','0','25'],['有 B','0','2','5','1','24']]):
 for x,s in zip([.075,.21,.39,.585,.725,.838],row):line(.685-j*.032,s,9.3,grey if not j else navy,x)
para(.572,'热木星判据为 a < 0.1 au 且 e < 0.1。越过 100 au 包括仍束缚的宽轨道。两次瓦解时 c 的初始近星点|仅为 6.72 和 7.82 au，短期混沌散射可能改变结局。两组均为零例，不能据此推算长期迁移率之比。')
line(.495,'02    牛顿引力筛查  /  同一批 32 对，最长 100 万年',13,teal)
d=pd.read_csv('draws.csv')
u=pd.read_csv('uniform/result.csv').join(d[['qc','ecc']],on='k');u=u[u.qc>10].sort_values('qc')
ax=f.add_axes([.14,.246,.76,.202])
for B,color,l in [(0,grey,'Without B'),(1,teal,'With B')]:
 z=u[u.B==B];ax.scatter(z.qc,z.qcmin,c=color,s=22,label=l)
ax.axhline(10,color=red,lw=1,ls='--');ax.set(xlabel='Initial periastron of c (au)',ylabel='Minimum sampled q of c (au)',ylim=(5,30));ax.legend(frameon=False,fontsize=8);ax.spines[['top','right']].set_visible(False)
para(.162,'初始近星点大于 10 au 的 18 对中，有 B 时 8 组越过 10 au，无 B 时 0 组。8 组步长减半后均复现。|将阈值改为 9 或 8 au，有 B 分别为 6 或 3 组，无 B 均为 0。该阈值用于描述轨道变化，不是迁移判据。|筛查在强激发时提前停止，图中数值仅覆盖停止前的时间。10 au 分组为探索性分析。')
line(.051,'模型基准   Yang, Su & Winn (2025), ApJ 986, 117   ·   doi.org/10.3847/1538-4357/add5f7',8.5,grey);save()
page(2,'四组长积分中，行星先被激发，随后离开主星')
para(.836,'另选 4 对初始近星点较大、远伴星扰动时间较短的轨道，用 IAS15、广义相对论和潮汐从起点积分|至 50 万年或终止事件。这是针对性试验，不能用 4 对的结局代表全部后验。下图为第 32 号样本。')
for j,(col,label) in enumerate([(6,'Eccentricity of c'),(2,'Eccentricity of b'),(4,'Mutual angle (deg)')]):
 ax=f.add_axes([.163,.636-.123*j,.735,.106])
 for B,color,l in [(0,grey,'Without B'),(1,teal,'With B')]:
  x=np.loadtxt('long/t32_%d.csv'%B,delimiter=',');ax.plot(x[:,0]/1000,x[:,col],c=color,label=l,lw=1.5)
 ax.set_xlim(0,131);ax.set_ylabel(label,fontsize=8);ax.spines[['top','right']].set_visible(False);ax.tick_params(labelsize=8)
 if j==0:ax.legend(frameon=False,fontsize=8,loc='upper left')
 if j<2:ax.set_xticklabels([])
 else:ax.set_xlabel('Time (kyr)',fontsize=9)
 for t in [92.8,112.4]:ax.axvline(t,c=red,ls=':',lw=.9)
line(.333,'虚线分别标出首次记录到 c 的近星点小于 10 au、b 的偏心率超过 0.4 的时刻。时间分辨率约 400 年。',8.6)
for j,row in enumerate([['样本','c 进入 10 au','b 的 e > 0.4','此时互倾角','越过 100 au','无 B 时 b 最大 e']]+[[str(k),f'{t:.1f}',f'{tb:.1f}',f'{I:.1f}°',f'{loss:.1f}',f'{mx:.3f}'] for k,t,tb,I,loss,mx in []]):
 for pos,s in zip([.075,.19,.355,.52,.657,.793],row):line(.292,s,9,teal,pos)
ev=pd.read_csv('events.csv');L=pd.read_csv('long/result.csv')
for j,k in enumerate([32,33,35,49]):
 z=ev.query('k==@k and B==1').set_index('event');b=L[L.k==k].set_index('B')
 for pos,s in zip([.075,.19,.355,.52,.657,.793],[str(k),'%.1f'%(z.loc['qc10','time']/1000),'%.1f'%(z.loc['e04','time']/1000),'%.1f°'%z.loc['e04','I'],'%.1f'%(b.loc[1,'t']/1000),'%.3f'%b.loc[0,'ebmax']]):line(.261-j*.026,s,9.5,navy,pos)
para(.136,'表中时间单位为千年。4 例进入激发阶段时仍接近共面，之后均在超过 100 au 时相对主星不再束缚。|这支持 B 能推动系统接近不稳定边界。是否由偏心率级联主导，还需检验相对近心点演化及能量交换。')
line(.052,'轨道根数在强散射时可瞬变。相对主星失去束缚不等于已逃离整个多星系统。',8.5,red);save()
page(3,'分段积分出现迁移，但单次轨迹对步长敏感')
line(.84,'第 20 号演示了完整的收缩路径，也说明单条轨迹不能验证形成机制。',11,red)
para(.797,'在 32 对快速筛查中，19 条轨道首次触发预警的时间晚于 1 万年。为检查后续潮汐收缩，保留当时|的位置和速度，切换至 IAS15、广义相对论与潮汐模型，继续至多 2 万年。该方法筛选了强扰动轨道，|切换前没有耗散，不能把所有短期和分段积分简单汇总为长期迁移效率。')
ax=f.add_axes([.147,.504,.748,.181])
for directory,color,lab in [('followB',teal,'0.150 yr'),('extended',red,'0.075 yr'),('verify',grey,'Direct IAS15')]:
 x=np.loadtxt(directory+'/t20_1.csv',delimiter=',');ax.semilogy(x[:,0]/1000,x[:,1],c=color,label=lab)
ax.axhline(.1,color=grey,ls='--');ax.legend(frameon=False);ax.set(xlim=(780,807),ylim=(.02,6),xlabel='Time (kyr)',ylabel='Planet semimajor axis (au)');ax.spines[['top','right']].set_visible(False)
para(.427,'灰线为全程直接积分，其他为两种前段步长。标准步长下，c 的偏心率从 0.327 上升到约 0.75。行星在约 79.7 万年|时收缩到 0.028 au。无 B 的配对轨道在 100 万年内保持在约 3 au。前段步长减半后，有 B 的行星仍|被激发，后段最大偏心率约 0.90，但截至 81.5 万年仍未完成迁移。两次切换时间也不同。')
line(.327,'复核时应优先比较统计分布',13,teal)
para(.285,'全程直接积分下，第 20 号在 72.76 万年时 c 进入 10 au，78.40 万年时行星偏心率超过 0.4，|此时互倾角 14.8°。79.66 万年时行星脱离主星束缚。第 31 号也在直接积分中失去束缚。|模拟未要求最终自旋与轨道反向。互倾角与恒星自旋倾角不同，不应把任何收缩都当作 HAT-P-7b。')
line(.171,'物理模型',12,teal)
para(.135,'REBOUND 4.6.0 与 REBOUNDx 4.6.2。采用 gr、tides_spin，恒定时间滞后取初始 1/(2nQ)。|恒星和行星的 Q 分别为 1e7 与 1e4，Love 数为 0.03 与 0.5，自转周期为 7 天与 10 小时。|假定转动惯量系数为 0.08 与 0.25。行星距主星小于约 0.014 au 时停止，判作瓦解或碰撞风险。')
save()
page(4,'哪些结果能用来判断迁移效率？')
line(.84,'有 B 时，部分初始较宽的系统出现潮汐收缩。对步长和初始相位的检验仍是关键。',11,red)
para(.801,'下表列出标准分段法中越过热木星判据的轨道。约 0.037 au 与 HAT-P-7b 当前尺度接近，|但初始相位、形成时轨道和潮汐效率均未由观测确定。单次符合半长轴不能重建系统历史。')
p=pd.read_csv('paired.csv')
for pos,s in zip([.075,.18,.317,.558,.75],['编号','远伴星 B','时间（千年）','终点 a（au）','终点 e']):line(.727,s,9.5,teal,pos)
for j,z in enumerate(p[p.outcome=='HJ'].itertuples()):
 for pos,s in zip([.075,.18,.317,.558,.75],[str(z.k),'有' if z.B else '无',f'{z.t_post/1000:.2f}',f'{z.aend_post:.4f}',f'{z.eend_post:.3f}']):line(.697-.027*j,s,9.5,navy,pos)
line(.562,'如何解读分母',13,teal)
para(.525,'初始 c 近星点大于 10 au 的 18 对中，无 B 的轨道全部通过 100 万年筛查，未触发后续积分。有 B 的|8 条触发后继续积分，3 条达到判据，对照为 0/18。步长减半后 3 例均未复现，不能当作长期形成率。|无 B 的第 12 号初始近星点 8.14 au，直接积分后越过 100 au。第 1 号减半步长后触及瓦解界限。')
line(.424,'与 Yang 等人的差异',13,teal)
para(.386,'抽样使用上一版含 2014 年干涉约束的后验，仅继承质量、半长轴、偏心率等条件。将行星重置在|3 au 圆轨道，质量 1.84 倍木星质量，初始 b–c 互倾角 10°。B 的质量取 0.15 倍太阳质量，轨道取|730 au、偏心率 0.7，相对行星的倾角在 40°–140° 均匀抽取。各平均近点角随机化。|本次从现今后验构造假想起点，没有要求演化终点同时满足今天 c 与 B 的天测约束。Yang 等人的|四体组跟踪至 400 Myr，本次只检查了早期演化。')
line(.235,'下一步验证设计',13,teal)
para(.197,'从形成时的轨道先验出发，随机化相位、外轨道与潮汐参数。以相同物理模型和终点配对积分，|单独统计留存热木星、瓦解、碰撞和逃逸。用末态似然筛选符合今天观测的系统，再比较效率差。|记录恒星自旋与轨道夹角、相对近心点角、能量变化及互倾角，区分偏心率级联、直接散射与|大互倾角诱发的迁移。对每个候选重复不同精度和相位，报告总体收敛性。')
line(.064,'数据包包含初始条件、脚本、事件表与轨迹。候选迁移仅表示在指定算法与时间窗内达到判据。',8.6,teal)
save();pdf.close()
